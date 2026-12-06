"""Command line entry point for portable progressive protein cationization."""
from __future__ import annotations

import argparse
import importlib.util
import json
import logging
import os
from pathlib import Path
import shutil
import sys

from .electrostatics import APBSConfig
from .workflow import WorkflowConfig, run
from .resources import default_parameters

LOG = logging.getLogger(__name__)
DEFAULT_PROBE_RADIUS_A = 1.369  # Na+ LJ half-Rmin used in the HSA reference protocol.
_CHOICES = {
    'engine': ('openmm', 'amber', 'sander', 'pmemd'),
    'solver': ('apbs', 'pbsa', 'coulomb'),
    'force_field': ('ff14SB', 'ff19SB', 'ff99SBildn'),
}


def _parse_threads(value):
    text = str(value).strip()
    if text.casefold() == 'auto':
        return 'auto'
    try:
        parsed = int(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"invalid thread count {value!r}; expected 'auto' or a positive integer"
        ) from exc
    if parsed < 1:
        raise argparse.ArgumentTypeError(f'thread count must be at least 1, got {parsed}')
    return parsed


def _project_root(settings):
    """Return explicit project root if configured or source tree if present; never leak site-packages."""
    configured = settings.get('project_root')
    if configured:
        return Path(configured)
    candidate = Path(__file__).resolve().parents[2]
    if (candidate / 'pyproject.toml').is_file():
        return candidate
    return Path.cwd()


def parser():
    command = argparse.ArgumentParser(
        prog='cationize-protein',
        description='Serial progressive carboxyl amidation, steric rotation, restrained minimization and PROPKA protonation checks. '
                    'Defaults use OpenMM + built-in screened Coulomb; optional APBS, Ambertools/Amber and Slurm remain explicit.',
    )
    subcommands = command.add_subparsers(dest='command', required=True)

    retrieve = subcommands.add_parser('fetch', help='Download a deposited PDB and/or UniProt sequence record')
    retrieve.add_argument('--pdb', help='Four-character PDB ID; deposited file is kept unchanged')
    retrieve.add_argument('--uniprot', help='UniProt accession or entry name; no structure is chosen automatically')
    retrieve.add_argument('--output', type=Path, required=True, help='New directory for downloaded records')

    modeling = subcommands.add_parser('model', help='Optional full native model with installed MODELLER or ESMFold2; then use prepare')
    modeling.add_argument('--method', choices=['modeller', 'esmfold'], required=True, help='Optional modeler; esmfold uses ESMFold2')
    modeling.add_argument('--fasta', type=Path, required=True, help='One complete native chain, 20 canonical amino acids')
    modeling.add_argument('--pdb', type=Path, help='Native incomplete template PDB; required for MODELLER only')
    modeling.add_argument('--output', type=Path, required=True, help='New directory for model, provenance and logs')
    modeling.add_argument('--python', help='Python of the optional modeler; otherwise its environment variable or current Python')
    modeling.add_argument('--esmfold-model', choices=['fast', 'full'], default='fast', help='ESMFold2 checkpoint; default: fast, single sequence')
    modeling.add_argument('--model-revision', default='main', help='Hugging Face checkpoint revision; resolved revision is recorded when available')
    modeling.add_argument('--device', choices=['auto', 'cpu', 'cuda'], default='auto', help='ESMFold2 device; auto selects CUDA when available, otherwise CPU')

    fitting = subcommands.add_parser('parameterize', help='Develop new templates sequentially without Slurm')
    fitting.add_argument('--project', type=Path, required=True, help='Parameter-development project containing work/models')
    fitting.add_argument('--names', nargs='+', help='Template names in execution order; default: all 28 new-fit states')

    check = subcommands.add_parser('check', help='Read-only protein PDB adequacy check')
    check.add_argument('pdb', type=Path)
    check.add_argument('--json', type=Path, help='Write a new machine-readable report')

    prepare = subcommands.add_parser('prepare', help='Repair initial heavy atoms with PDBFixer and assign histidines with PROPKA')
    prepare.add_argument('pdb', type=Path, help='Native protein-only PDB; supplied coordinates and residue states are preserved')
    prepare.add_argument('--output', type=Path, required=True, help='New directory for original.pdb, protein.pdb and preparation.log')
    prepare.add_argument('--ph', type=float, default=7.4, help='Initial histidine PROPKA pH (default: 7.4)')
    prepare.add_argument('--protonation', choices=['propka', 'fixed'], default='propka', help='Default: PROPKA assigns histidine charge; fixed retains supplied states')
    prepare.add_argument('--uniprot-record', type=Path, help='Optional local uniprot.json from fetch: map exact intrachain disulfides by sequence, verify SG geometry and write CYX/SSBOND/CONECT')

    doctor = subcommands.add_parser('doctor', help='Report Python dependencies and optional external programs')
    doctor.add_argument('--json', action='store_true', help='Print the dependency report as JSON; write no files')

    execute = subcommands.add_parser(
        'run',
        help='Create or automatically resume a verified progressive run',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    command.run_parser = execute

    io_group = execute.add_argument_group('Inputs and outputs')
    source = io_group.add_mutually_exclusive_group()
    source.add_argument('--pdb', type=Path, help='Native PDB with complete heavy atoms and explicit histidine states')
    source.add_argument('--topology', type=Path, help='Prepared protein-only topology: Amber (.parm7/.prmtop), GROMACS (.top), CHARMM (.psf) or OpenMM (.xml)')
    io_group.add_argument('--coordinates', type=Path, help='Coordinates matching --topology (.rst7/.inpcrd, .gro, .crd/.pdb or state.json), required with --topology')
    io_group.add_argument('--output', type=Path, help='New output directory or the same verified run to resume')
    io_group.add_argument('--percentages', nargs='+', default=['25', '50', '75', '100'],
                          help='Percentages of all carboxyl groups, rounded half up; 0%% is always exported')
    io_group.add_argument('--formats', nargs='+', choices=['amber', 'openmm', 'gromacs'], default=['amber'],
                          help='Physical parameter exports; PDB and OpenMM XML/JSON checkpoints are always retained')
    io_group.add_argument('--parameters', type=Path, default=default_parameters(),
                          help='Residue libraries; default uses the bundled validated library')

    core_group = execute.add_argument_group('Core scientific settings')
    core_group.add_argument('--force-field', choices=_CHOICES['force_field'],
                            help='Protein force field (default: ff14SB or saved preference)')
    core_group.add_argument('--protonation', choices=['propka', 'fixed'], default='propka',
                            help='Native protonation checks at baseline and each step')
    core_group.add_argument('--ph', type=float, default=7.4,
                            help='PROPKA pH; introduced ammonium groups remain +1')
    core_group.add_argument('--solver', choices=_CHOICES['solver'],
                            help='Electrostatic potential model (default: coulomb; apbs/pbsa use external binaries)')
    core_group.add_argument('--engine', choices=_CHOICES['engine'],
                            help='Minimization engine (default: openmm; amber/sander/pmemd require AmberTools/Amber)')
    core_group.add_argument('--restraint-atoms', choices=['backbone', 'heavy'], default='backbone',
                            help='Restrained native atoms: backbone (MD default) or heavy (anchors crystal native heavy atoms for docking)')

    perf_group = execute.add_argument_group('Performance and execution control')
    perf_group.add_argument('--platform', choices=['auto', 'CPU', 'CUDA', 'OpenCL', 'Reference'], default='auto',
                            help='OpenMM platform; auto picks CUDA, then OpenCL, then CPU')
    perf_group.add_argument('--threads', type=_parse_threads, default='auto',
                            help='OpenMM CPU threads (auto uses up to 8 cores on CPU or 1 alongside GPU)')
    perf_group.add_argument('--relaxed-ranking', action=argparse.BooleanOptionalAction, default=False,
                            help='Rank every step on the minimized structure instead of planning on the input structure')
    perf_group.add_argument('--site-order', type=Path,
                            help='Replay a previous SITE_ORDER.csv instead of ranking')
    perf_group.add_argument('--export-every-step', action=argparse.BooleanOptionalAction, default=False,
                            help='Export and round-trip validate every substitution step, not only saved stages')
    perf_group.add_argument('--verbose', action='store_true', help='Enable debug logging')

    cfg_group = execute.add_argument_group('Configuration file')
    cfg_group.add_argument('--config', type=Path, help='TOML settings file; explicit flags override it')
    cfg_group.add_argument('--init-config', type=Path, metavar='PATH', help='Write an annotated TOML template to a new file and exit')
    cfg_group.add_argument('--write-config', type=Path, metavar='PATH', help='Save resolved settings of this run to a new TOML file')

    adv_group = execute.add_argument_group('Advanced physics, solver, and restraint options')
    adv_group.add_argument('--probe-radius', type=float, default=DEFAULT_PROBE_RADIUS_A,
                           help='Na probe Lennard-Jones half-Rmin in Å (distinct from PB ion radius)')
    adv_group.add_argument('--sampling-spacing', '--grid-spacing', type=float, default=1.0,
                           help='Lattice spacing inside candidate sampling spheres in Å')
    adv_group.add_argument('--sphere-radius', type=float, default=5.0,
                           help='Sampling sphere radius around carboxyl oxygens in Å')
    adv_group.add_argument('--temperature', type=float, default=298.0, help='Electrostatic temperature in K')
    adv_group.add_argument('--solvent-dielectric', type=float, default=78.5, help='Solvent relative permittivity')
    adv_group.add_argument('--salt', type=float, default=0.15, help='Symmetric monovalent salt concentration in M')
    adv_group.add_argument('--solute-dielectric', type=float, default=2.0, help='PB solute dielectric (apbs/pbsa)')
    adv_group.add_argument('--pb-ion-radius', type=float, default=2.0, help='PB electrolyte ion exclusion radius in Å')
    adv_group.add_argument('--pb-spacing', type=float, default=0.75, help='Maximum PB fine-grid spacing in Å')
    adv_group.add_argument('--apbs', help='Explicit APBS executable path or name')
    adv_group.add_argument('--pbsa', help='Explicit Amber PBSA executable path or name')
    adv_group.add_argument('--pbsa-nonlinear', action=argparse.BooleanOptionalAction, default=False,
                           help='PBSA only: nonlinear PB solver instead of linear ICCG')
    adv_group.add_argument('--keep-maps', action=argparse.BooleanOptionalAction, default=False,
                           help='Retain per-step APBS/PBSA DX potential maps')
    adv_group.add_argument('--engine-executable', help='Explicit serial sander or pmemd executable')
    adv_group.add_argument('--restraint', type=float, default=10.0, help='Harmonic position restraint in kcal/(mol Å²)')
    adv_group.add_argument('--tolerance', type=float, default=0.1, help='Minimization RMS force tolerance in kcal/(mol Å)')
    adv_group.add_argument('--max-iterations', type=int, default=20000, help='Maximum minimizer iterations')
    adv_group.add_argument('--beam-width', type=int, default=8, help='Steric rotamer beam-search width')

    return command


def installed_settings():
    path = Path(sys.prefix) / 'cationize-protein-settings.json'
    if not path.exists():
        return {}
    if path.is_symlink():
        raise ValueError('Installation settings must not be symlinks')
    value = json.loads(path.read_text())
    if not isinstance(value, dict) or value.get('schema_version') != 1:
        raise ValueError('Unsupported installation settings format')
    return value


def _available_choices(args, project):
    """Inspect current capabilities again, including software installed later."""
    from .dependencies import find_executable
    from .forcefields import force_field_status

    openmm = importlib.util.find_spec('openmm') is not None
    serial = {name: bool(find_executable(name, project)) for name in ('sander', 'pmemd')}
    if args.engine_executable and shutil.which(args.engine_executable):
        for name in serial:
            serial[name] = True
    solvers = {
        name: bool(shutil.which(getattr(args, name))) if getattr(args, name) else bool(find_executable(name, project))
        for name in ('apbs', 'pbsa')
    }
    return {
        'engine': {'openmm': openmm, 'amber': any(serial.values()), **serial},
        'solver': {**solvers, 'coulomb': True},
        'force_field': {
            name: bool(force_field_status(name).get('available')) if openmm else False
            for name in _CHOICES['force_field']
        },
    }


def run_choices(args, settings, project):
    """Resolve new-run choices directly from CLI flags, saved settings, or Python defaults.

    Committed RUN.json choices always take precedence on resume. No interactive stdin
    prompt is issued.
    """
    del project  # Preserved in signature for callers/tests.
    defaults = {'engine': 'openmm', 'solver': 'coulomb', 'force_field': 'ff14SB'}
    output = Path(args.output)
    previous = {}
    if output.is_symlink():
        raise ValueError('Output directories must not be symlinks')
    if output.exists():
        marker = output / 'RUN.json'
        if not output.is_dir() or marker.is_symlink() or not marker.is_file():
            raise ValueError('Existing output is not a recognized committed run; use a new directory')
        previous = json.loads(marker.read_text())
        if not isinstance(previous, dict) or previous.get('schema_version') != 2:
            raise ValueError('Existing run has an unsupported configuration format')
        if any(key not in previous for key in defaults):
            raise ValueError('Existing run is missing its scientific choices')
    selected = {
        key: getattr(args, key) or previous.get(key) or settings.get(key, default)
        for key, default in defaults.items()
    }
    for key, value in selected.items():
        if value not in _CHOICES[key]:
            raise ValueError(f'Unknown saved {key}: {value!r}')
    return selected


def _run_arguments(command, argv, args):
    """Merge a TOML file under the explicit flags and check the required inputs."""
    if args.config is not None:
        from .config import load_config

        run_parser = command.run_parser
        choices = {action.dest: tuple(action.choices) for action in run_parser._actions if action.choices}
        choices.update(force_field=_CHOICES['force_field'], protonation=('propka', 'fixed'))
        try:
            values = load_config(args.config, choices)
        except (OSError, ValueError) as exc:
            command.error(str(exc))
        # A structure named on the command line replaces the one in the file.
        if args.pdb is not None:
            for key in ('pdb', 'topology', 'coordinates'):
                values.pop(key, None)
        elif args.topology is not None:
            values.pop('pdb', None)
        run_parser.set_defaults(**values)
        args = command.parse_args(argv)
    if (args.pdb is None) == (args.topology is None):
        command.error('supply exactly one of --pdb or --topology (or set it in --config)')
    if args.output is None:
        command.error('--output is required (or set output.directory in --config)')
    return args


def _resolve_platform(requested, output):
    if requested != 'auto':
        return requested
    marker = Path(output) / 'RUN.json'
    if marker.is_file():
        return json.loads(marker.read_text()).get('platform', 'CPU')
    from .minimization import fastest_platform

    chosen = fastest_platform()
    LOG.info('Platform auto selected %s', chosen)
    return chosen


def _resolve_threads(requested, platform, output):
    if requested != 'auto':
        return int(requested)
    marker = Path(output) / 'RUN.json'
    if marker.is_file():
        return int(json.loads(marker.read_text()).get('threads', 1))
    return min(8, os.cpu_count() or 1) if platform == 'CPU' else 1


def main(argv=None):
    command = parser()
    args = command.parse_args(argv)
    if args.command == 'model':
        from .modeling import build_model

        print(f'Optional native modeling: {args.method}; PDBFixer preparation remains the default.', flush=True)
        try:
            report = build_model(
                args.fasta, args.output, method=args.method, template=args.pdb,
                esmfold_model=args.esmfold_model, device=args.device,
                python=args.python, revision=args.model_revision,
            )
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            print(f'Native modeling: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print('\n'.join(report['messages']))
        print(f'Structural candidate: {args.output}/protein.pdb')
        return 0
    if args.command == 'fetch':
        from .fetch import fetch

        try:
            report = fetch(args.output, pdb_id=args.pdb, uniprot_id=args.uniprot)
        except (ValueError, OSError) as exc:
            print(f'Database retrieval: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print('\n'.join(report['messages']))
        print(f'Downloaded records: {args.output}')
        return 0
    if args.command == 'doctor':
        from .dependencies import format_report, inspect_dependencies

        try:
            settings = installed_settings()
            project = _project_root(settings)
            report = inspect_dependencies(
                project,
                sys.executable,
                **{
                    key: settings.get(key, default)
                    for key, default in {'engine': 'openmm', 'solver': 'coulomb', 'force_field': 'ff14SB'}.items()
                },
            )
        except (ValueError, OSError) as exc:
            command.error(str(exc))
        print(json.dumps(report, indent=2) if args.json else format_report(report))
        return 0 if report['capabilities']['runtime']['available'] else 1
    if args.command == 'check':
        from .preflight import check_pdb

        try:
            report = check_pdb(args.pdb, args.json)
        except (ValueError, OSError) as exc:
            command.error(str(exc))
        print(f"PDB check: {'PASS' if report['ok'] else 'FAIL'}; {report['residue_count']} residues, {report['atom_count']} atoms")
        for issue in report['issues']:
            print(f"{issue['severity'].upper()}: {issue['message']} {issue['action']}")
        return 0 if report['ok'] else 1
    if args.command == 'prepare':
        from .preparation import prepare_pdb

        try:
            report = prepare_pdb(
                args.pdb, args.output, pH=args.ph, protonation=args.protonation,
                uniprot_record=args.uniprot_record,
            )
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            print(f'PDB preparation: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print('\n'.join(report['messages']))
        print(f'Prepared PDB: {report["pdb"]}')
        return 0
    if args.command == 'parameterize':
        from .parameter_serial import run_serial

        logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
        try:
            result = run_serial(args.project, args.names)
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            logging.error('%s', exc)
            return 1
        logging.info('Parameterization complete: %s', ', '.join(result['completed']))
        return 0
    if args.init_config is not None:
        from .config import render_config, write_new

        defaults = vars(command.parse_args(['run']))
        defaults.update(
            pdb=None, parameters=None, output=None,
            engine='openmm', solver='coulomb', force_field='ff14SB',
            platform='auto', threads='auto', restraint_atoms='backbone',
            percentages=['25', '50', '75', '100'],
        )
        text = render_config(defaults).replace('# pdb =', 'pdb = "prepared/protein.pdb"', 1)
        text = text.replace('# directory =', 'directory = "series"', 1)
        try:
            write_new(args.init_config, text)
        except OSError as exc:
            command.error(str(exc))
        print(f'Configuration template: {args.init_config}')
        return 0

    args = _run_arguments(command, argv, args)
    if args.topology is not None and args.coordinates is None:
        command.error('--coordinates is required with --topology')
    if args.pdb is not None and args.coordinates is not None:
        command.error('--coordinates is only valid with --topology')
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.WARNING,
        format='%(levelname)s: %(message)s',
    )
    logging.getLogger().setLevel(logging.DEBUG if args.verbose else logging.WARNING)
    logging.getLogger('cationize_protein').setLevel(logging.DEBUG if args.verbose else logging.INFO)
    try:
        from .dependencies import find_executable

        settings = installed_settings()
        project = _project_root(settings)
        choices = run_choices(args, settings, project)
        field, engine, solver = choices['force_field'], choices['engine'], choices['solver']
        binary = (args.apbs if solver == 'apbs' else args.pbsa) if solver != 'coulomb' else 'not-used'
        if solver != 'coulomb':
            binary = binary or find_executable(solver, project)
            saved = settings.get('executables', {}).get(solver)
            if not binary and saved and Path(saved).is_file():
                binary = saved
            if not binary:
                raise ValueError(
                    f'{solver.upper()} was not found; install it separately (docs/OPTIONAL_SOFTWARE.md) '
                    f'or provide --{solver} /path/to/{solver}'
                )
        formats = tuple(dict.fromkeys(args.formats))
        platform = _resolve_platform(args.platform, args.output) if engine == 'openmm' else 'CPU'
        threads = _resolve_threads(args.threads, platform, args.output) if engine == 'openmm' else 1
        LOG.info(
            'Run settings: engine=%s (%s, %d threads); solver=%s; force field=%s; restraints=%s; Na probe=%.4g A',
            engine, platform, threads, solver, field, args.restraint_atoms, args.probe_radius,
        )
        apbs = APBSConfig(
            executable=binary, temperature_K=args.temperature,
            solute_dielectric=args.solute_dielectric, solvent_dielectric=args.solvent_dielectric,
            salt_M=args.salt, ion_radius_A=args.pb_ion_radius, spacing_A=args.pb_spacing,
        )
        config = WorkflowConfig(
            output_dir=args.output, parameters_dir=args.parameters,
            apbs=apbs, probe_radius_A=args.probe_radius,
            topology_path=args.topology, coordinates_path=args.coordinates,
            pdb_path=args.pdb, percentages=tuple(args.percentages),
            sampling_spacing_A=args.sampling_spacing, keep_maps=args.keep_maps,
            platform=platform, beam_width=args.beam_width,
            sphere_radius_A=args.sphere_radius, threads=threads,
            export_every_step=args.export_every_step, site_order_path=args.site_order,
            relaxed_ranking=args.relaxed_ranking, max_iterations=args.max_iterations,
            restraint_kcal_A2=args.restraint, restraint_atoms=args.restraint_atoms,
            tolerance_kcal_A=args.tolerance, force_field=field, engine=engine,
            engine_executable=args.engine_executable, solver=solver,
            pbsa_nonlinear=args.pbsa_nonlinear, protonation=args.protonation,
            pH=args.ph, formats=formats,
        )
        from .config import render_config, write_new

        resolved = dict(
            vars(args), engine=engine, solver=solver, force_field=field,
            platform=platform, threads=threads, formats=list(formats),
        )
        if solver != 'coulomb':
            resolved[solver] = binary
        if args.write_config is not None:
            write_new(
                args.write_config,
                render_config(resolved, base_dir=args.write_config.resolve().parent),
            )
        run_toml_text = render_config(resolved, base_dir=Path(args.output).resolve())
        try:
            result = run(config)
        finally:
            # Keep a readable copy of the settings next to every committed run.
            output = Path(args.output)
            if (output / 'RUN.json').is_file() and not (output / 'run.toml').exists():
                write_new(output / 'run.toml', run_toml_text)
    except (ValueError, RuntimeError, OSError, ImportError) as exc:
        logging.error('%s', exc)
        return 1
    LOG.info(
        'Complete: %d/%d groups modified; stages %s',
        result['final_modified_groups'], result['total_carboxyl_groups'], ', '.join(result['stages']),
    )
    return 0
