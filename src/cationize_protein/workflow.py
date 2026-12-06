"""Serial progressive amidation with explicit physical and protonation choices.

Each committed step contains the current structure, complete parameters,
PROPKA history and checked exports. Resume never changes a committed artifact.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from decimal import Decimal, InvalidOperation, ROUND_HALF_UP
import fcntl
import json
import logging
import importlib.metadata
import importlib.util
import math
import numbers
from pathlib import Path
import shutil
from types import SimpleNamespace

import numpy as np

from . import builder, catalog, checkpoints as _checkpoints, parameter_assignment
from ._hashing import sha256_file as _sha
from ._placement import reproducible_placement
from .electrostatics import APBSConfig
from .potential_solvers import screened_coulomb, solve
from . import site_selection
from .sterics import RotatableBond, choose_rotamer, derive_rotations
from .topology import LEGACY_ALIASES, _REUSED_MAPS, inspect_structure

LOG = logging.getLogger(__name__)
_VALIDATED = {'validated', 'reused_validated_HSA_template',
              'RESP_capped_Amber_and_OpenMM_validated'}

_json = _checkpoints.write_json
verify_artifacts = _checkpoints.verify_artifacts
_attempt_directory = _checkpoints.attempt_directory
_copy_artifact = _checkpoints.copy_artifact
_read_checkpoint = _checkpoints.read_checkpoint
_write_site_order = _checkpoints.write_site_order


class WorkflowError(RuntimeError):
    """A run cannot proceed without changing or repairing an explicit input."""


@dataclass(frozen=True)
class WorkflowConfig:
    output_dir: Path
    parameters_dir: Path
    apbs: APBSConfig
    probe_radius_A: float
    topology_path: Path | None = None
    coordinates_path: Path | None = None
    pdb_path: Path | None = None
    percentages: tuple = (25, 50, 75, 100)
    sampling_spacing_A: float = 1.0
    keep_maps: bool = False
    platform: str = 'CPU'
    restraint_kcal_A2: float = 10.0
    restraint_atoms: str = 'backbone'
    tolerance_kcal_A: float = 0.1
    max_iterations: int = 20000
    beam_width: int = 8
    force_field: str = 'ff14SB'
    engine: str = 'openmm'
    engine_executable: str | None = None
    solver: str = 'coulomb'
    pbsa_nonlinear: bool = False
    protonation: str = 'propka'
    pH: float = 7.4
    formats: tuple = ('amber',)
    sphere_radius_A: float = 5.0
    threads: int = 1
    export_every_step: bool = False
    site_order_path: Path | None = None
    relaxed_ranking: bool = False


def stage_counts(total_groups: int, percentages=(25, 50, 75, 100)):
    """Sorted output labels/counts, including baseline; decimal ROUND_HALF_UP."""
    if isinstance(total_groups, bool) or not isinstance(total_groups, numbers.Integral) or total_groups < 0:
        raise ValueError('total_groups must be a nonnegative integer')
    parsed = []
    try:
        for value in percentages:
            percentage = Decimal(str(value))
            if not percentage.is_finite() or not 0 <= percentage <= 100 or percentage in parsed:
                raise ValueError('Percentages must be unique finite values between 0 and 100')
            parsed.append(percentage)
    except InvalidOperation as exc:
        raise ValueError('Invalid percentage') from exc
    parsed = sorted(set(parsed) | {Decimal(0)})
    return [(format(p.normalize(), 'f'), int((Decimal(int(total_groups)) * p / 100).quantize(Decimal(1), rounding=ROUND_HALF_UP))) for p in parsed]


def validate_inputs(config: WorkflowConfig):
    """Read-only validation/fingerprint, also guarding automatic run reuse."""
    paired = config.topology_path is not None and config.coordinates_path is not None
    if (config.topology_path is None) != (config.coordinates_path is None) or paired == (config.pdb_path is not None):
        raise ValueError('Supply topology plus coordinates, or one native PDB')
    for name in ('probe_radius_A', 'sampling_spacing_A', 'sphere_radius_A', 'restraint_kcal_A2', 'tolerance_kcal_A'):
        value = getattr(config, name)
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be finite and positive')
    if not isinstance(config.max_iterations, int) or config.max_iterations < 1 or not isinstance(config.beam_width, int) or config.beam_width < 1:
        raise ValueError('Iteration count and beam width must be positive integers')
    if config.restraint_atoms not in {'backbone', 'heavy'}:
        raise ValueError("restraint_atoms must be 'backbone' or 'heavy'")
    if isinstance(config.threads, bool) or not isinstance(config.threads, int) or config.threads < 1:
        raise ValueError('Thread count must be a positive integer')
    labels = [label for label, _ in stage_counts(0, config.percentages)]
    replay = None
    if config.site_order_path is not None:
        replay = Path(config.site_order_path).resolve()
        if not replay.is_file():
            raise FileNotFoundError(replay)
        site_selection.read_site_order(replay)
    parameters = Path(config.parameters_dir).resolve()
    if not (parameters / 'manifest.json').is_file():
        raise FileNotFoundError(parameters / 'manifest.json')
    inputs = {}
    for name, value in [('topology', config.topology_path), ('coordinates', config.coordinates_path), ('pdb', config.pdb_path)]:
        if value is not None:
            path = Path(value).resolve()
            if not path.is_file():
                raise FileNotFoundError(path)
            inputs[name + '_path'], inputs[name + '_sha256'] = str(path), _sha(path)
    from .forcefields import profile
    profile(config.force_field)
    if config.engine not in {'openmm','amber','sander','pmemd'} or config.solver not in {'apbs','pbsa','coulomb'}:
        raise ValueError('Unknown minimization engine or electrostatic solver')
    if config.solver=='pbsa' and config.apbs.spacing_A>1.4:
        raise ValueError('PBSA ipb=2 requires grid spacing no larger than its 1.4 A solvent probe')
    if config.protonation not in {'propka','fixed'} or not np.isfinite(config.pH) or not 0<=config.pH<=14:
        raise ValueError('Choose propka/fixed protonation and a pH between 0 and 14')
    if not config.formats or set(config.formats)-{'amber','openmm','gromacs'}:
        raise ValueError('Choose amber, openmm and/or gromacs export formats')
    if config.protonation=='propka' and importlib.util.find_spec('propka') is None:
        raise WorkflowError('PROPKA is required; run the private installer or explicitly choose --protonation fixed')
    executable = shutil.which(str(config.apbs.executable)) if config.solver!='coulomb' else None
    if config.solver!='coulomb' and executable is None:
        raise WorkflowError(f'{config.solver.upper()} executable is unavailable: {config.apbs.executable}')
    settings = asdict(config.apbs)
    settings['executable'] = str(Path(executable).resolve()) if executable else None
    engine_binary=None
    if config.engine!='openmm':
        from .minimization import amber_executable
        engine_binary=amber_executable(config.engine,config.engine_executable)
    signature = dict(schema_version=2, inputs=inputs, parameters_dir=str(parameters),
                     parameter_bundle_sha256={p.name:_sha(p) for p in sorted(parameters.iterdir())
                         if p.is_file() and p.suffix in {'.lib','.json','.xml','.csv'}},
                     native_forcefield_sha256=_native_field_hashes(config.force_field),
                     apbs=settings, apbs_sha256=_sha(executable) if executable else None, percentages=labels,
                     probe_radius_A=float(config.probe_radius_A), sampling_spacing_A=float(config.sampling_spacing_A),
                     sphere_radius_A=float(config.sphere_radius_A),
                     site_selection=dict(rule=site_selection.SITE_RULE, tolerance_kBT=site_selection.TOLERANCE_KBT,
                                         window_A=site_selection.WINDOW_A,
                                         ranking='relaxed' if config.relaxed_ranking else 'planned',
                                         replay_order_sha256=_sha(replay) if replay else None),
                     keep_maps=config.keep_maps, platform=config.platform, threads=config.threads,
                     export_every_step=config.export_every_step,
                     restraint_kcal_A2=config.restraint_kcal_A2,
                     restraint_atoms=config.restraint_atoms,
                     tolerance_kcal_A=config.tolerance_kcal_A, max_iterations=config.max_iterations,
                     beam_width=config.beam_width,
                     force_field=config.force_field,engine=config.engine,solver=config.solver,pbsa_nonlinear=config.pbsa_nonlinear,
                     engine_executable=engine_binary,engine_sha256=_sha(engine_binary) if engine_binary else None,
                     protonation=config.protonation,pH=config.pH,formats=list(config.formats),
                     dependency_versions={name: _version(name) for name in ('openmm','parmed','propka','numpy','scipy')},
                     implementation_sha256={name: _sha(Path(__file__).with_name(name)) for name in
                                            ('workflow.py', 'checkpoints.py', 'topology.py', 'electrostatics.py', 'sterics.py',
                                             'builder.py', 'openmm_backend.py', 'catalog.py', 'off.py',
                                             'forcefields.py','parameter_assignment.py','minimization.py','exports.py','amber_bundle.py',
                                             'protonation.py','native_states.py','preflight.py','potential_solvers.py','gromacs_export.py',
                                             'residue_library.py','_hashing.py','_placement.py','site_selection.py')})
    output = Path(config.output_dir)
    if output.is_symlink():
        raise WorkflowError('Output directories must not be symlinks')
    if output.exists():
        marker = output / 'RUN.json'
        if not output.is_dir() or not marker.is_file() or marker.is_symlink():
            raise WorkflowError('Existing output is not a recognized committed run; use a new directory')
        if json.loads(marker.read_text()) != signature:
            raise WorkflowError('Existing run inputs or settings differ; use a new output directory')
    return signature


def _version(name):
    try:return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:return 'not installed'


def _native_field_hashes(force_field):
    from .forcefields import data_directory,profile
    try:directory=data_directory()
    except ImportError:return {'runtime':'OpenMM not installed'}
    return {name:_sha(directory/name) for name in (profile(force_field)['xml'],'implicit/gbn2.xml')}


def require_validated_template(parameters_dir, candidate):
    """Validate exactly the selected target; pending candidates are never skipped."""
    directory = Path(parameters_dir)
    manifest = json.loads((directory / 'manifest.json').read_text())
    name = candidate.target_spec['name']
    entries = [entry for entry in manifest.get('templates', []) if entry.get('name') == name]
    entry = entries[0] if len(entries) == 1 else {}
    status = entry.get('status', 'missing or ambiguous manifest entry')
    if status not in _VALIDATED:
        raise WorkflowError(f'Selected site {candidate.candidate_id} requires {name}; template status: {status}')
    for field in ('parent', 'context', 'modified_groups'):
        if entry.get(field) != candidate.target_spec.get(field):
            raise WorkflowError(f'Selected site {candidate.candidate_id}: {name} manifest chemistry differs')
    library = directory / (name + '.lib')
    if not library.is_file() or library.is_symlink() or not entry.get('library_sha256') or _sha(library) != entry['library_sha256']:
        raise WorkflowError(f'Selected site {candidate.candidate_id}: {name} library missing or hash mismatch')
    return library


def _used_templates(info, parameters_dir):
    names = sorted({residue.source_spec['name'] for residue in info.residues if residue.source_spec})
    for name in names:
        require_validated_template(parameters_dir, SimpleNamespace(candidate_id='existing:' + name, target_spec=catalog.by_name(name)))
    return names


def _normalize_labels(structure):
    disulfide = {id(atom.residue) for bond in structure.bonds
                 if bond.atom1.name == bond.atom2.name == 'SG'
                 for atom in (bond.atom1, bond.atom2)}
    truncated = {}
    for residue in structure.residues:
        raw_chain = str(residue.chain or '').strip()
        if raw_chain:
            short = raw_chain[0]
            if short in truncated and truncated[short] != raw_chain:
                raise WorkflowError(
                    f'PDB chain IDs {truncated[short]!r} and {raw_chain!r} collide under 1-character PDB truncation'
                )
            truncated[short] = raw_chain
        residue.name = LEGACY_ALIASES.get(residue.name, residue.name)
        if raw_chain and len(raw_chain) > 1:
            residue.chain = raw_chain[0]
        if residue.insertion_code and len(str(residue.insertion_code).strip()) > 1:
            residue.insertion_code = ''
        if residue.name == 'HIS':
            hydrogens = {atom.name for atom in residue.atoms} & {'HD1', 'HE2'}
            if not hydrogens:
                raise WorkflowError('HIS needs explicit HD1/HE2 hydrogens or a declared HID/HIE/HIP state')
            residue.name = 'HIP' if len(hydrogens) == 2 else 'HID' if 'HD1' in hydrogens else 'HIE'
        if residue.name == 'CYS' and id(residue) in disulfide:
            residue.name = 'CYX'
    return structure


def _repair_bad_xh_bonds(typed, parameters, force_field):
    """Locally relax only hydrogen positions if PDBFixer/addHydrogens placed distorted X-H bonds."""
    from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
    from openmm.app import CutoffNonPeriodic
    from .forcefields import load_forcefield

    if not typed.bonds:
        return typed
    xyz = np.asarray(typed.coordinates, dtype=float)
    xh_pairs = np.array(
        [(b.atom1.idx, b.atom2.idx) for b in typed.bonds
         if b.atom1.atomic_number == 1 or b.atom2.atomic_number == 1],
        dtype=int,
    )
    if not len(xh_pairs):
        return typed
    dists = np.linalg.norm(xyz[xh_pairs[:, 0]] - xyz[xh_pairs[:, 1]], axis=1)
    bad = (dists < 0.65) | (dists > 1.50)
    if not np.any(bad):
        return typed
    LOG.warning(
        'Detected %d distorted X-H bond(s) after hydrogen placement (min %.3f A, max %.3f A); '
        'running deterministic H-only local relaxation with heavy atoms fixed',
        int(np.sum(bad)), float(np.min(dists[bad])), float(np.max(dists[bad])),
    )
    ff = load_forcefield(parameters, force_field, implicit=False, names=[])
    local_system = ff.createSystem(
        typed.topology,
        nonbondedMethod=CutoffNonPeriodic,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=None,
        rigidWater=False,
        removeCMMotion=False,
    )
    heavy_mask = np.array([a.atomic_number != 1 for a in typed.atoms], dtype=bool)
    for i in np.flatnonzero(heavy_mask):
        local_system.setParticleMass(int(i), 0.0)
    integrator = VerletIntegrator(0.001 * unit.picoseconds)
    try:
        platform = Platform.getPlatformByName('CPU')
        properties = {'Threads': '1'}
    except Exception:
        platform = Platform.getPlatformByName('Reference')
        properties = {}
    context = Context(local_system, integrator, platform, properties)
    try:
        context.setPositions(xyz * unit.angstrom)
        LocalEnergyMinimizer.minimize(
            context, 10.0 * unit.kilojoules_per_mole / unit.nanometer, 500
        )
        new_xyz = np.asarray(
            context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom),
            dtype=float,
        )
    finally:
        del context, integrator
    if not np.allclose(new_xyz[heavy_mask], xyz[heavy_mask], atol=1e-6, rtol=0.0):
        raise WorkflowError('Hydrogen-only local repair moved heavy-atom coordinates')
    new_xyz[heavy_mask] = xyz[heavy_mask]
    typed.coordinates = new_xyz
    return typed


def _pdb_structure(path, parameters, force_field='ff14SB', pH=7.4, *,
                   allow_automatic_histidines=False, pdb_report=None):
    raw = []
    last = None
    for line in Path(path).read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')):
            if line[16:17].strip():
                raise WorkflowError('PDB alternate locations must be resolved before use')
            key = line[21:27]
            if key != last:
                original = line[17:20].strip()
                supported = {spec['parent'] for spec in catalog.templates()} | {'HIS'}
                if original not in supported or original in {'CYM'}:
                    raise WorkflowError(f'Unsupported native PDB state {original}; use a prepared parameterized topology')
                raw.append(original)
                last = key
    import parmed
    from openmm.app import Modeller, PDBFile
    from .forcefields import load_forcefield
    pdb = PDBFile(str(path))
    if pdb_report is None:
        from .preflight import check_pdb
        pdb_report = check_pdb(path)
    _verify_declared_disulfides(pdb, pdb_report)
    residues = list(pdb.topology.residues())
    if len(raw) != len(residues):
        raise WorkflowError('PDB residue identities are ambiguous; provide one resolved model')
    variants = []
    for residue, original in zip(residues, raw):
        names = {atom.name for atom in residue.atoms()}
        if original in {'HID', 'HIE', 'HIP'}:
            if (original == 'HID' and 'HE2' in names) or (original == 'HIE' and 'HD1' in names):
                raise WorkflowError('Declared histidine state contradicts its explicit ring hydrogens')
            variants.append(original)
        elif residue.name == 'HIS':
            present = names & {'HD1', 'HE2'}
            if not present:
                if not allow_automatic_histidines:
                    raise WorkflowError('Ambiguous HIS protonation; use prepare for initial PROPKA assignment or provide HID/HIE/HIP labels')
                variants.append(None)
            else:
                variants.append('HIP' if len(present) == 2 else 'HID' if 'HD1' in present else 'HIE')
        else:
            if original == 'CYX':
                sulfur = next((atom for atom in residue.atoms() if atom.name == 'SG'), None)
                if sulfur is None or not any(sulfur in (a, b) and a.name == b.name == 'SG' for a, b in pdb.topology.bonds()):
                    raise WorkflowError('A declared CYX PDB residue has no SG-SG bond')
            variants.append(None)
    modeller = Modeller(pdb.topology, pdb.positions)
    with reproducible_placement() as platform:
        modeller.addHydrogens(load_forcefield(parameters, force_field, names=[]), pH=pH, variants=variants, platform=platform)
    structure = parmed.openmm.load_topology(modeller.topology, xyz=modeller.positions)
    for residue, variant in zip(structure.residues, variants):
        if variant:
            residue.name = variant
    structure = _normalize_labels(structure)
    typed, system = parameter_assignment.parameterize(structure, parameters, force_field=force_field, names=[])
    typed = _repair_bad_xh_bonds(typed, parameters, force_field)
    return typed, system


def _verify_declared_disulfides(pdb,report):
    observed={tuple(sorted((a.residue.index+1,b.residue.index+1))) for a,b in pdb.topology.bonds()
              if a.name==b.name=='SG'}
    for declaration in report.get('ssbond_declarations',[]):
        pair=tuple(sorted(declaration.get('residue_ordinals',[])))
        if len(pair)!=2 or pair not in observed:
            raise WorkflowError(f'Declared disulfide {pair} is absent from the prepared graph; review its SG coordinates/connectivity')


def _load_topology_and_coordinates(topology_path, coordinates_path):
    """Load Amber (.parm7/.prmtop), GROMACS (.top), CHARMM (.psf) or OpenMM (.xml) topology with coordinates."""
    import parmed
    from openmm import XmlSerializer, unit
    from openmm.app import PDBFile
    top_path = Path(topology_path)
    crd_path = Path(coordinates_path)
    if top_path.suffix.lower() == '.xml':
        system = XmlSerializer.deserialize(top_path.read_text())
        if crd_path.suffix.lower() == '.json':
            data = json.loads(crd_path.read_text())
            if 'graph' in data and isinstance(data['graph'], dict):
                graph = data['graph']
                untyped = parmed.Structure()
                for source in graph['residues']:
                    residue = parmed.Residue(
                        source['name'], source['source_number'], chain=source.get('chain', ''),
                        insertion_code=source.get('insertion_code', ''), segid=source.get('segid', ''),
                        list=untyped.residues,
                    )
                    untyped.residues.append(residue)
                masses = data.get('masses') or [0.0] * len(graph['atoms'])
                for atom, mass in zip(graph['atoms'], masses):
                    created = parmed.Atom(name=atom['name'], atomic_number=atom['atomic_number'], mass=mass)
                    untyped.residues[atom['residue']].add_atom(created)
                    untyped.atoms.append(created)
                for edge in graph['bonds']:
                    i, j = edge[0], edge[1]
                    order = edge[2] if len(edge) > 2 else 1.0
                    untyped.bonds.append(parmed.Bond(untyped.atoms[i], untyped.atoms[j], order=order))
                structure = parmed.openmm.load_topology(
                    untyped.topology, system, xyz=np.array(graph['coordinates_A']) * unit.angstrom
                )
                for source, residue in zip(graph['residues'], structure.residues):
                    residue.name = source['name']
                    residue.number = source['source_number']
                    residue.chain = source.get('chain', '')
                return structure
            elif 'coordinates_A' in data and 'atoms' in data:
                pdb_candidate = crd_path.with_name('protein.pdb')
                if pdb_candidate.is_file():
                    pdb = PDBFile(str(pdb_candidate))
                    return parmed.openmm.load_topology(
                        pdb.topology, system, xyz=np.array(data['coordinates_A']) * unit.angstrom
                    )
                untyped = parmed.Structure()
                res_map = {}
                for atom in data['atoms']:
                    r_idx = int(atom['residue_index'])
                    if r_idx not in res_map:
                        res = parmed.Residue(atom['residue'], r_idx + 1, chain='A', list=untyped.residues)
                        untyped.residues.append(res)
                        res_map[r_idx] = res
                    created = parmed.Atom(name=atom['name'], atomic_number=int(atom['atomic_number']))
                    res_map[r_idx].add_atom(created)
                    untyped.atoms.append(created)
                for i, j in data.get('bonds', []):
                    untyped.bonds.append(parmed.Bond(untyped.atoms[int(i)], untyped.atoms[int(j)], order=1.0))
                return parmed.openmm.load_topology(
                    untyped.topology, system, xyz=np.array(data['coordinates_A']) * unit.angstrom
                )
            raise WorkflowError(f'Unsupported JSON coordinate format in {crd_path}')
        elif crd_path.suffix.lower() in {'.pdb', '.ent'}:
            pdb = PDBFile(str(crd_path))
            return parmed.openmm.load_topology(pdb.topology, system, xyz=pdb.positions)
        else:
            loaded_crd = parmed.load_file(str(crd_path))
            if hasattr(loaded_crd, 'topology') and len(getattr(loaded_crd, 'atoms', [])) == system.getNumParticles():
                return parmed.openmm.load_topology(
                    loaded_crd.topology, system, xyz=np.asarray(loaded_crd.coordinates) * unit.angstrom
                )
            raise WorkflowError('OpenMM XML topology requires a coordinate file with residue/atom topology (.pdb, .gro or state.json)')
    try:
        return parmed.load_file(str(top_path), xyz=str(crd_path))
    except Exception:
        structure = parmed.load_file(str(top_path))
        crd = parmed.load_file(str(crd_path))
        coords = getattr(crd, 'coordinates', None)
        if coords is None:
            raise
        structure.coordinates = np.asarray(coords)
        return structure


def _initial_structure(config, *, pdb_report=None):
    if config.pdb_path is not None:
        return _pdb_structure(config.pdb_path, config.parameters_dir, config.force_field, config.pH, pdb_report=pdb_report)
    structure = _normalize_labels(_load_topology_and_coordinates(config.topology_path, config.coordinates_path))
    typed, system = parameter_assignment.parameterize(structure,config.parameters_dir,force_field=config.force_field)
    info = inspect_structure(typed)
    _used_templates(info, config.parameters_dir)
    return typed, system


def _native_reference(info, mode='backbone'):
    if mode == 'heavy':
        return {
            f'{residue.ordinal}|{name}': info.coordinates[index].tolist()
            for residue in info.residues
            for name, index in residue.native_atom_indices.items()
            if info.atoms[index].atomic_number != 1
        }
    return {f'{residue.ordinal}|{name}': info.coordinates[index].tolist()
            for residue in info.residues for name, index in residue.native_atom_indices.items()
            if name in {'N', 'CA', 'C', 'O', 'SG'} and index in info.protected_atoms}


def _restraint_indices(info, mode='backbone'):
    if mode == 'heavy':
        native_heavy = {
            index
            for residue in info.residues
            for index in residue.native_atom_indices.values()
            if info.atoms[index].atomic_number != 1
        }
        return tuple(sorted(set(info.protected_atoms) | native_heavy))
    return tuple(info.protected_atoms)


def _reference_positions(info, reference):
    positions = info.coordinates.copy()
    for residue in info.residues:
        for name, index in residue.native_atom_indices.items():
            key = f'{residue.ordinal}|{name}'
            if key in reference:
                positions[index] = reference[key]
    return positions


def inherited_atom_map(structure, residue_state, template, target_spec):
    """Map retained heavy atoms and every unchanged attached hydrogen explicitly."""
    old = {atom.name: atom for atom in structure.residues[residue_state.ordinal - 1].atoms}
    product = {atom.name: atom for atom in template.atoms}
    roles = _REUSED_MAPS.get(target_spec.get('reused_from'), {})
    mapping = {}
    for native, index in residue_state.native_atom_indices.items():
        atom = structure.atoms[index]
        target = roles.get(native, native)
        if atom.atomic_number != 1 and target in product:
            mapping[atom.name] = target
    old_graph = {name: set() for name in old}
    new_graph = {name: set() for name in product}
    for bond in structure.bonds:
        if bond.atom1.name in old and bond.atom2.name in old and bond.atom1.residue is structure.residues[residue_state.ordinal - 1] and bond.atom2.residue is bond.atom1.residue:
            old_graph[bond.atom1.name].add(bond.atom2.name)
            old_graph[bond.atom2.name].add(bond.atom1.name)
    for bond in template.bonds:
        new_graph[bond.atom1.name].add(bond.atom2.name)
        new_graph[bond.atom2.name].add(bond.atom1.name)
    for source, target in list(mapping.items()):
        before = sorted(name for name in old_graph[source] if old[name].atomic_number == 1)
        after = sorted(name for name in new_graph[target] if product[name].atomic_number == 1)
        if len(before) != len(after):
            raise WorkflowError(f'Inherited atom {source} changes attached hydrogen count')
        same = sorted(set(before) & set(after))
        mapping.update((name, name) for name in same)
        mapping.update(zip([name for name in before if name not in same], [name for name in after if name not in same]))
    return mapping


def _rotatable_bonds(structure, info, ordinal):
    members = set(info.residues[ordinal - 1].atom_indices)
    local_nodes = set(members)
    local_edges = []
    for i, j in info.bonds:
        if i in members or j in members:
            local_nodes.add(i)
            local_nodes.add(j)
            local_edges.append((i, j))
    ordered_nodes = sorted(local_nodes)
    remap = {old: new for new, old in enumerate(ordered_nodes)}
    remapped_bonds = [(remap[i], remap[j]) for i, j in local_edges]
    local_graph = [set() for _ in ordered_nodes]
    for i, j in local_edges:
        local_graph[remap[i]].add(remap[j])
        local_graph[remap[j]].add(remap[i])
    local_residue_ids = [str(info.atoms[old].residue_ordinal) for old in ordered_nodes]
    local_protected = {remap[i] for i in info.protected_atoms if i in remap}
    local_disulfides = tuple(
        (remap[i], remap[j]) for i, j in info.disulfide_bonds if i in remap and j in remap
    )
    axes = []
    for bond in structure.bonds:
        i, j = bond.atom1.idx, bond.atom2.idx
        if i not in members or j not in members or min(bond.atom1.atomic_number, bond.atom2.atomic_number) == 1 or float(bond.order) > 1.1:
            continue
        # Preserve amide and guanidinium/amidinium resonance when OFF has order 1.
        if {bond.atom1.atomic_number, bond.atom2.atomic_number} == {6, 7}:
            carbon = i if bond.atom1.atomic_number == 6 else j
            rc = remap[carbon]
            if (any(info.atoms[ordered_nodes[k]].atomic_number == 8 for k in local_graph[rc])
                    or sum(info.atoms[ordered_nodes[k]].atomic_number == 7 for k in local_graph[rc]) >= 2):
                continue
        for base, tip in ((i, j), (j, i)):
            try:
                derive_rotations(remapped_bonds, [RotatableBond(remap[base], remap[tip])], local_residue_ids,
                                 protected_atoms=local_protected,
                                 disulfide_bonds=local_disulfides)
            except ValueError:
                continue
            axes.append(RotatableBond(base, tip))
            break
    return sorted(axes, key=lambda axis: (axis.base, axis.tip))


def _geometry(info):
    if not info.bonds:
        return dict(min_bond_A=None, max_bond_A=None)
    edges = np.asarray(info.bonds, dtype=int)
    distances = np.linalg.norm(info.coordinates[edges[:, 0]] - info.coordinates[edges[:, 1]], axis=1)
    min_d = float(np.min(distances))
    max_d = float(np.max(distances))
    if min_d < 0.6 or max_d > 2.5:
        bad = np.flatnonzero((distances < 0.6) | (distances > 2.5))[:8]
        details = ', '.join(
            f'{info.atoms[edges[k, 0]].residue_name} '
            f'{info.residues[info.atoms[edges[k, 0]].residue_ordinal - 1].chain_id}:'
            f'{info.residues[info.atoms[edges[k, 0]].residue_ordinal - 1].original_id or info.atoms[edges[k, 0]].residue_ordinal} '
            f'{info.atoms[edges[k, 0]].name}-{info.atoms[edges[k, 1]].name}={distances[k]:.3f} A'
            for k in bad
        )
        raise WorkflowError(f'Invalid covalent geometry after placement/minimization: {details}')
    return dict(min_bond_A=min_d, max_bond_A=max_d)


def _export_amber(structure, directory):
    """Optional checked interchange files; XML/JSON remains authoritative."""
    import parmed
    top, rst = directory / 'protein.parm7', directory / 'protein.rst7'
    try:
        amber = parmed.amber.AmberParm.from_structure(structure)
        amber.save(str(top), overwrite=False)
        amber.save(str(rst), format='rst7', overwrite=False)
        restored = parmed.load_file(str(top), xyz=str(rst))
        before, after = inspect_structure(structure), inspect_structure(restored)
        if before.bonds != after.bonds or not np.allclose(before.coordinates, after.coordinates, atol=1e-6, rtol=0) or not np.allclose(before.charges_e, after.charges_e, atol=1e-7, rtol=0) or not np.allclose(before.lj_radii_A, after.lj_radii_A, atol=1e-7, rtol=0):
            raise WorkflowError('ParmEd Amber round trip changed physical data')
        return dict(validated=True, files=[top.name, rst.name])
    except Exception as exc:
        for path in (top, rst):
            if path.exists():
                path.rename(path.with_name('UNVALIDATED_' + path.name))
        return dict(validated=False, error=str(exc), authority='Use system.xml and state.json')


def _vacuum_system(structure, parameters_dir, force_field):
    """Return (structure, System), reusing the vacuum assignment the structure already carries."""
    assigned = getattr(structure, '_cationize_assignment', None)
    if assigned and assigned['force_field'] == force_field and not assigned['implicit_GBn2']:
        return structure, structure._cationize_system
    return parameter_assignment.parameterize(structure, parameters_dir, force_field=force_field)


def _save_checkpoint(structure, system, directory, metadata, *,
                     formats=None, force_field='ff14SB', audit_directory=None, preflight=None):
    return _checkpoints.save_checkpoint(
        structure, system, directory, metadata,
        formats=formats, force_field=force_field,
        audit_directory=audit_directory, preflight=preflight,
        vacuum_fn=_vacuum_system,
    )


def _export_stage(root, label, checkpoint, metadata):
    return _checkpoints.export_stage(root, label, checkpoint, metadata, copy_fn=_copy_artifact)


def _minimize(structure, config, reference_positions, directory=None, *, restraint_indices=None):
    from .minimization import minimize
    indices = _restraint_indices(inspect_structure(structure), config.restraint_atoms) if restraint_indices is None else restraint_indices
    return minimize(structure,config.parameters_dir,force_field=config.force_field,engine=config.engine,
        executable=config.engine_executable,directory=directory,reference_positions=reference_positions,
        restraint_kcal_A2=config.restraint_kcal_A2,tolerance_kcal_A=config.tolerance_kcal_A,
        max_iterations=config.max_iterations,platform=config.platform,threads=config.threads,
        restraint_indices=indices)


def _checkpoint_protonation(protonation):
    """Strip bulky per-atom mappings from STEP_COMPLETE summaries while keeping persistence state."""
    if protonation.get('mode') == 'fixed':
        return protonation
    history = protonation.get('history', {})
    summary = dict(
        mode=protonation.get('mode'),
        pH=protonation.get('pH'),
        proposed_native_states=history.get('proposed_native_states', {}),
        applicable_native_states=history.get('applicable_native_states', {}),
        has_unsupported_proposals=history.get('has_unsupported_proposals', False),
        policy_file='protonation/POLICY.json',
        history=dict(proposed_native_states=history.get('proposed_native_states', {})),
    )
    if 'state_changes' in protonation:
        summary['state_changes'] = protonation['state_changes']
    return summary


def _protonate(structure,directory,config,reference,previous=None):
    """Audit one chemical step; rebuild only supported persistent native changes."""
    if config.protonation=='fixed':return structure,dict(mode='fixed',history={})
    LOG.info('Checking native protonation with PROPKA at pH %.2f; introduced ammonium groups remain +1',config.pH)
    from .protonation import audit
    from .native_states import apply_native_states,supported_native_contexts
    directory=Path(directory)
    contexts=supported_native_contexts(config.force_field)
    record=audit(structure,directory/'before',previous_proposals=previous,pH=config.pH,
                 supported_native_states=set(contexts))
    info=inspect_structure(structure)
    changes=dict(record['applicable_native_states'])
    for ordinal,state in list(changes.items()):
        if info.residues[int(ordinal)-1].context not in contexts[state]:
            del changes[ordinal]
            for decision in record['decisions']:
                if str(decision['residue_ordinal'])==ordinal:
                    decision.update(status='held_unsupported_context',reason=f'{config.force_field} has no matching native terminal/context template for {state}')
            record['has_unsupported_proposals']=True
    record['applicable_native_states']=changes
    disk_record = {k: v for k, v in record.items() if k != 'mapping'}
    policy_disk = dict(mode='propka', pH=config.pH, before=disk_record, history_same_as='before')
    result=dict(mode='propka',pH=config.pH,before=disk_record,history=disk_record)
    if changes:
        LOG.info('PROPKA: rebuilding native states %s, then minimizing again',changes)
        structure,_,applied=apply_native_states(structure,changes,config.parameters_dir,force_field=config.force_field)
        current=inspect_structure(structure)
        structure,minimum=_minimize(structure,config,_reference_positions(current,reference),directory/'rebuild_minimum')
        # A post-minimum audit checks the new structure but cannot constitute
        # a second chemical step for the persistence criterion.
        after=audit(structure,directory/'after',previous_proposals=None,pH=config.pH,supported_native_states=set(contexts))
        after_disk = {k: v for k, v in after.items() if k != 'mapping'}
        result.update(state_changes=applied,rebuild_minimization=minimum,after=after_disk,history=after_disk)
        policy_disk = result
    held=[d for d in result['history']['decisions'] if d['status'].startswith('held_unsupported') or d['status']=='held_modified_template']
    if held:LOG.warning('PROPKA: %d proposals retained because their fitted/native template is unavailable; see protonation/POLICY.json',len(held))
    directory.mkdir(parents=True,exist_ok=True)
    _json(directory/'POLICY.json', policy_disk, compact=True)
    return structure,result


_MBONDI2_RADII = {1: 1.2, 6: 1.7, 7: 1.55, 8: 1.5, 15: 1.85, 16: 1.8}


def _assign_plan_residue_params(replaced, residx, parameters_dir, force_field):
    """Assign exact ForceField charges/LJ/mbondi2 radii to one mutated residue in O(1)."""
    import parmed as pmd
    from .forcefields import load_forcefield

    residue = replaced.residues[residx]
    target_name = residue.name
    try:
        ff = load_forcefield(parameters_dir, force_field, implicit=False, names=[target_name])
        nb_gen = next(g for g in ff._forces if type(g).__name__ == 'NonbondedGenerator')
        ft = ff._templates[target_name]
    except Exception:
        return None
    n_bonded_h = set()
    for b in replaced.bonds:
        a1, a2 = b.atom1, b.atom2
        if a1.residue is residue and a2.residue is residue:
            if a1.atomic_number == 1 and a2.atomic_number == 7:
                n_bonded_h.add(a1.idx)
            elif a2.atomic_number == 1 and a1.atomic_number == 7:
                n_bonded_h.add(a2.idx)
    half_rmin_scale = 10.0 * (2.0 ** (1.0 / 6.0)) * 0.5
    for atom in residue.atoms:
        ta = ft.atoms[ft.getAtomIndexByName(atom.name)]
        nb_p = nb_gen.params.paramsForType[ta.type]
        atom.charge = float(ta.parameters.get('charge', nb_p.get('charge', atom.charge)))
        sigma_nm = float(nb_p['sigma'])
        eps_kj = float(nb_p['epsilon'])
        rmin_half = sigma_nm * half_rmin_scale
        eps_kcal = eps_kj / 4.184
        atype = pmd.AtomType(
            name=str(atom.type or ta.type),
            number=None,
            mass=float(atom.mass),
            atomic_number=int(atom.atomic_number),
        )
        atype.set_lj_params(eps=eps_kcal, rmin=rmin_half)
        atom.atom_type = atype
        atom.solvent_radius = 1.3 if atom.idx in n_bonded_h else _MBONDI2_RADII.get(atom.atomic_number, 1.5)
    # Invalidate stale ParmEd/system caches inherited from prior mutations.
    for attr in ('_cationize_system', '_cationize_atom_types', '_cationize_assignment'):
        if hasattr(replaced, attr):
            delattr(replaced, attr)
    return replaced


def _mutate(structure, info, candidate, library, config, reference, directory=None, *, relax=True, fast_plan=False):
    import parmed
    templates = parmed.amber.AmberOFFLibrary.parse(str(library))
    template = templates[candidate.target_spec['name']]
    state = info.residues[candidate.residue_ordinal - 1]
    mapping = inherited_atom_map(structure, state, template, candidate.target_spec)
    replaced = builder.replace_residue(structure, state.ordinal - 1, template, mapping)
    typed = _assign_plan_residue_params(replaced, state.ordinal - 1, config.parameters_dir, config.force_field) if (fast_plan or relax) else None
    if typed is None:
        names = sorted(set(_used_templates(info, config.parameters_dir)) | {candidate.target_spec['name']})
        # A partial state can disappear when its remaining terminal/side group is changed.
        present = {residue.name for residue in replaced.residues}
        names = [name for name in names if name in present]
        typed, _ = parameter_assignment.parameterize(replaced, config.parameters_dir, force_field=config.force_field, names=names)
    current = inspect_structure(typed)
    placement = _geometry(current)
    axes = _rotatable_bonds(typed, current, state.ordinal)
    steric = dict(rotations_degrees=[], reason='No permitted nonamide heavy-atom rotation')
    if axes:
        typed.coordinates, steric = choose_rotamer(
            current.coordinates, current.bonds, current.lj_radii_A, axes,
            residue_ids=[str(atom.residue_ordinal) for atom in current.atoms],
            protected_atoms=current.protected_atoms, disulfide_bonds=current.disulfide_bonds,
            beam_width=config.beam_width)
    current = inspect_structure(typed)
    if relax:
        minimized, minimization = _minimize(
            typed, config, _reference_positions(current, reference), directory,
            restraint_indices=_restraint_indices(current, config.restraint_atoms),
        )
        final, system = _vacuum_system(minimized, config.parameters_dir, config.force_field)
        final_info = inspect_structure(final)
    elif fast_plan and getattr(typed, '_cationize_system', None) is None:
        final, system, minimization = typed, None, None
        final_info = current
    else:
        final, system = _vacuum_system(typed, config.parameters_dir, config.force_field)
        minimization = None
        final_info = inspect_structure(final)
    if len(final_info.residues) != len(info.residues) or sum(len(r.modified_groups) for r in final_info.residues) != sum(len(r.modified_groups) for r in info.residues) + 1:
        raise WorkflowError('Mutation did not add exactly one independent chemical group')
    old_ss = {tuple(sorted((info.atoms[i].residue_ordinal, info.atoms[j].residue_ordinal))) for i, j in info.disulfide_bonds}
    new_ss = {tuple(sorted((final_info.atoms[i].residue_ordinal, final_info.atoms[j].residue_ordinal))) for i, j in final_info.disulfide_bonds}
    if old_ss != new_ss:
        raise WorkflowError('Mutation changed the native disulfide set')
    for before, after in zip(info.residues, final_info.residues):
        roles = ('N', 'C', 'CB')
        if all(name in before.native_atom_indices and name in after.native_atom_indices for name in (*roles, 'CA')):
            first = np.array([info.coordinates[before.native_atom_indices[name]] - info.coordinates[before.native_atom_indices['CA']] for name in roles])
            second = np.array([final_info.coordinates[after.native_atom_indices[name]] - final_info.coordinates[after.native_atom_indices['CA']] for name in roles])
            if np.linalg.det(first) * np.linalg.det(second) <= 0 or abs(np.linalg.det(second)) < .1:
                raise WorkflowError(f'Mutation inverted or flattened alpha stereochemistry at residue {before.ordinal}')
    return final, system, dict(atom_map=mapping, placement_geometry=placement,
                               final_geometry=_geometry(final_info), sterics=steric, minimization=minimization)


def _carboxyl_groups(info):
    """Map each candidate to (carbon, oxygen, oxygen) atom indices."""
    neighbours = {}
    for i, j in info.bonds:
        neighbours.setdefault(i, set()).add(j)
        neighbours.setdefault(j, set()).add(i)
    groups = {}
    for candidate in info.candidates:
        first, second = candidate.oxygen_indices
        carbon = neighbours.get(first, set()) & neighbours.get(second, set())
        if len(carbon) != 1:
            raise WorkflowError(f'Carboxyl group {candidate.candidate_id} has no unique carbon')
        groups[candidate.candidate_id] = (next(iter(carbon)), first, second)
    return groups


def _rank_sites(structure, info, step, total_groups, attempt, config):
    """Score the remaining groups; returns (ordered rows, tied ids, ranking record, solver record)."""
    LOG.info('Step %d/%d: evaluating %s potential for %d remaining carboxyl groups',
             step,total_groups,config.solver.upper(),len(info.candidates))
    groups = _carboxyl_groups(info)
    sampling = dict(spacing_A=config.sampling_spacing_A, sphere_radius_A=config.sphere_radius_A)
    samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, groups, config.probe_radius_A, **sampling)
    has_points = lambda found: any(len(index) for index in found.indices.values())
    buried_fallback = False
    if groups and not has_points(samples):
        buried_fallback = True
        LOG.warning(
            'Step %d/%d: no remaining carboxyl group is accessible at probe radius %.4g A (%s); '
            'proceeding with buried-site fallback',
            step, total_groups, config.probe_radius_A, ', '.join(sorted(groups)),
        )
        samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, groups, 0.0, **sampling)
        if not has_points(samples):
            samples = site_selection.sample_sites(info.coordinates, np.full(len(info.lj_radii_A), 0.25),
                                                  groups, 0.0, **sampling)
    scores,pb=solve(structure,info,samples,attempt/'pb',config.apbs,solver=config.solver,
        provenance=dict(step=step,total_carboxyl_groups=total_groups),keep_map=config.keep_maps,
        pbsa_nonlinear=config.pbsa_nonlinear)
    rows, unavailable = site_selection.rank_sites(scores, samples, spacing_A=config.sampling_spacing_A)
    ranking, tied = site_selection.order_sites(rows, info.candidates)
    if unavailable and not buried_fallback:
        LOG.warning(
            'Step %d/%d: %d buried carboxyl group(s) not accessible at probe radius %.4g A (%s); '
            'ranking accessible sites first',
            step, total_groups, len(unavailable), config.probe_radius_A, ', '.join(unavailable),
        )
    record = dict(rule=site_selection.SITE_RULE, rows=[asdict(row) for row in ranking], unavailable=unavailable)
    if buried_fallback:
        record['buried_fallback'] = True
    if len(tied) > 1:
        record['tied_at_top'] = tied
        LOG.warning('Step %d/%d: %d sites have the same score (symmetry copies); residue order selects %s from %s',
                    step, total_groups, len(tied), tied[0], ', '.join(tied))
    return ranking, tied, record, pb


def _selection_record(info, step, candidate, ranking, tied, *, replayed):
    """Row of SITE_ORDER.csv for ``candidate`` given the ranking it came from (may be empty)."""
    row = next((item for item in ranking if item.candidate_id == candidate.candidate_id), None)
    others = [item.score_kBT for item in ranking if item is not row]
    state = info.residues[candidate.residue_ordinal - 1]
    gap = max(0.0, min(others) - row.score_kBT) if row and others else None
    return row, dict(step=step, candidate_id=candidate.candidate_id, chain=state.chain_id,
                     residue=state.original_id or '', residue_name=state.input_name, group=candidate.group,
                     score_kBT=row.score_kBT if row else None,
                     gap_to_next_kBT=gap,
                     tied_sites=len(tied) if ranking else None, replayed=replayed,
                     rule_choice=ranking[0].candidate_id if ranking else None)


def _rank_from_cache(site_cache, info, config, step, total_groups):
    """Build exact ranking outputs from per-candidate cached sample potentials."""
    pieces, weights, phi_parts, indices, offset = [], [], [], {}, 0
    for cid in _carboxyl_groups(info):
        entry = site_cache[cid]
        pts, w, phi = entry['points'], entry['weights'], entry['phi']
        indices[cid] = np.arange(offset, offset + len(pts))
        if len(pts):
            pieces.append(pts)
            weights.append(w)
            phi_parts.append(phi)
            offset += len(pts)
    if not pieces:
        return [], sorted(info.candidates, key=lambda c: c.candidate_id), {}, None
    points = np.concatenate(pieces, axis=0)
    samples = site_selection.SiteSamples(
        points, indices, np.zeros(len(points), dtype=bool), np.concatenate(weights)
    )
    scores = np.concatenate(phi_parts)
    rows, unavailable = site_selection.rank_sites(scores, samples, spacing_A=config.sampling_spacing_A)
    ranking, tied = site_selection.order_sites(rows, info.candidates)
    if unavailable:
        LOG.warning(
            'Step %d/%d: %d buried carboxyl group(s) not accessible at probe radius %.4g A (%s); '
            'ranking accessible sites first',
            step, total_groups, len(unavailable), config.probe_radius_A, ', '.join(unavailable),
        )
    record = dict(rule=site_selection.SITE_RULE, rows=[asdict(row) for row in ranking], unavailable=unavailable)
    if len(tied) > 1:
        record['tied_at_top'] = tied
        LOG.warning('Step %d/%d: %d sites have the same score (symmetry copies); residue order selects %s from %s',
                    step, total_groups, len(tied), tied[0], ', '.join(tied))
    return ranking, tied, record, (scores, samples)


def _plan_site_order(config, structure, reference, total_groups, count, directory):
    """Order of the next ``count`` substitutions, ranked on the structure without any minimization.

    The substituted residues are placed by the template and the steric rotation search only, so
    the plan depends on the input structure and settings, not on the minimizer or the platform.
    Protonation is the one supplied with the input.
    """
    directory = Path(directory)
    if directory.exists():
        failed = _attempt_directory(directory.parent / 'partial_plans', 0)
        directory.rename(failed / 'plan')
    selections = []
    use_incremental = config.solver == 'coulomb' and count > 1
    fast_plan = config.solver != 'pbsa'
    site_cache = None
    prev_mut = None
    for step in range(1, count + 1):
        info = inspect_structure(structure)
        attempt = directory / f'{step:06d}'
        attempt.mkdir(parents=True)
        cand_by_id = {c.candidate_id: c for c in info.candidates}
        if not use_incremental or site_cache is None or prev_mut is None:
            if not use_incremental:
                ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
            else:
                LOG.info('Step %d/%d: evaluating COULOMB potential for %d remaining carboxyl groups',
                         step, total_groups, len(info.candidates))
                groups = _carboxyl_groups(info)
                sampling = dict(spacing_A=config.sampling_spacing_A, sphere_radius_A=config.sphere_radius_A)
                samples = site_selection.sample_sites(
                    info.coordinates, info.lj_radii_A, groups, config.probe_radius_A, **sampling
                )
                if groups and not any(len(idx) for idx in samples.indices.values()):
                    ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
                    site_cache = None
                else:
                    scores, _ = solve(
                        structure, info, samples, attempt / 'pb', config.apbs, solver='coulomb',
                        provenance=dict(step=step, total_carboxyl_groups=total_groups), keep_map=config.keep_maps,
                    )
                    site_cache = {}
                    for cid, (_, o1, o2) in groups.items():
                        idx = samples.indices[cid]
                        pts = samples.points[idx]
                        mid = (info.coordinates[o1] + info.coordinates[o2]) * 0.5
                        half_oo = max(
                            float(np.linalg.norm(info.coordinates[o1] - mid)),
                            float(np.linalg.norm(info.coordinates[o2] - mid)),
                        )
                        extent = config.sphere_radius_A + site_selection.WINDOW_A + half_oo + 0.05
                        site_cache[cid] = dict(
                            mid=mid, extent=extent, points=pts,
                            weights=samples.weights[idx], phi=scores[idx],
                        )
                    ranking, tied, record, _ = _rank_from_cache(site_cache, info, config, step, total_groups)
        else:
            LOG.info('Step %d/%d: incrementally updating COULOMB potential for %d remaining carboxyl groups',
                     step, total_groups, len(info.candidates))
            prev_cid, prev_ord, old_res_xyz, old_res_q, old_max_lj = prev_mut
            site_cache.pop(prev_cid, None)
            new_indices = list(info.residues[prev_ord - 1].atom_indices)
            new_res_xyz = info.coordinates[new_indices]
            new_res_q = info.charges_e[new_indices]
            new_max_lj = float(np.max(info.lj_radii_A[new_indices]))
            mut_pts = np.vstack([old_res_xyz, new_res_xyz])
            mut_center = np.mean(mut_pts, axis=0)
            mut_radius = float(np.max(np.linalg.norm(mut_pts - mut_center, axis=1)))
            reach_mut = mut_radius + max(old_max_lj, new_max_lj) + config.probe_radius_A + site_selection.WINDOW_A
            groups = _carboxyl_groups(info)
            affected_groups, unaffected_cids = {}, []
            for cid, tri in groups.items():
                entry = site_cache.get(cid)
                if (entry is None
                        or cand_by_id[cid].residue_ordinal == prev_ord
                        or float(np.linalg.norm(entry['mid'] - mut_center)) <= reach_mut + entry['extent']):
                    affected_groups[cid] = tri
                else:
                    unaffected_cids.append(cid)
            if affected_groups:
                aff_samples = site_selection.sample_sites(
                    info.coordinates, info.lj_radii_A, affected_groups, config.probe_radius_A,
                    spacing_A=config.sampling_spacing_A, sphere_radius_A=config.sphere_radius_A,
                )
                aff_scores = np.zeros(len(aff_samples.points))
                if len(aff_samples.points):
                    aff_scores[~aff_samples.blocked] = screened_coulomb(
                        info.coordinates, info.charges_e, aff_samples.points[~aff_samples.blocked],
                        temperature_K=config.apbs.temperature_K,
                        dielectric=config.apbs.solvent_dielectric,
                        salt_M=config.apbs.salt_M,
                    )
                for cid, (_, o1, o2) in affected_groups.items():
                    idx = aff_samples.indices[cid]
                    pts = aff_samples.points[idx]
                    mid = (info.coordinates[o1] + info.coordinates[o2]) * 0.5
                    half_oo = max(
                        float(np.linalg.norm(info.coordinates[o1] - mid)),
                        float(np.linalg.norm(info.coordinates[o2] - mid)),
                    )
                    extent = config.sphere_radius_A + site_selection.WINDOW_A + half_oo + 0.05
                    site_cache[cid] = dict(
                        mid=mid, extent=extent, points=pts,
                        weights=aff_samples.weights[idx], phi=aff_scores[idx],
                    )
            slices, pts_chunks, offset = [], [], 0
            for cid in unaffected_cids:
                pts = site_cache[cid]['points']
                if len(pts):
                    slices.append((cid, offset, offset + len(pts)))
                    pts_chunks.append(pts)
                    offset += len(pts)
            if pts_chunks:
                all_pts = np.concatenate(pts_chunks, axis=0)
                delta = (
                    screened_coulomb(
                        new_res_xyz, new_res_q, all_pts,
                        temperature_K=config.apbs.temperature_K,
                        dielectric=config.apbs.solvent_dielectric,
                        salt_M=config.apbs.salt_M,
                    )
                    - screened_coulomb(
                        old_res_xyz, old_res_q, all_pts,
                        temperature_K=config.apbs.temperature_K,
                        dielectric=config.apbs.solvent_dielectric,
                        salt_M=config.apbs.salt_M,
                    )
                )
                for cid, a, b in slices:
                    site_cache[cid]['phi'] = site_cache[cid]['phi'] + delta[a:b]
            if groups and not any(len(site_cache[cid]['points']) for cid in groups):
                ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
                site_cache = None
            else:
                ranking, tied, record, _ = _rank_from_cache(site_cache, info, config, step, total_groups)
        if not ranking:
            raise WorkflowError('No accessible unmodified carboxyl group remains')
        _json(attempt / 'ranking.json', record, compact=True)
        candidate = cand_by_id[ranking[0].candidate_id]
        _, selection = _selection_record(info, step, candidate, ranking, tied, replayed=False)
        selections.append(selection)
        LOG.info('Plan step %d: %s (score %.6g kBT)', step, candidate.candidate_id, ranking[0].score_kBT)
        if use_incremental:
            res_idx = list(info.residues[candidate.residue_ordinal - 1].atom_indices)
            prev_mut = (
                candidate.candidate_id,
                candidate.residue_ordinal,
                info.coordinates[res_idx].copy(),
                info.charges_e[res_idx].copy(),
                float(np.max(info.lj_radii_A[res_idx])),
            )
        structure, _, _ = _mutate(
            structure, info, candidate, require_validated_template(config.parameters_dir, candidate),
            config, reference, relax=False, fast_plan=fast_plan,
        )
    return selections


def _one_step(structure, info, step, total_groups, steps_root, config, reference,previous_protonation=None,export=True,
              forced_site=None, planned=None):
    """One substitution. ``forced_site`` follows a site order file; ``planned`` is the plan row for this step."""
    attempt = _attempt_directory(steps_root, step)
    by_id = {candidate.candidate_id: candidate for candidate in info.candidates}
    target = forced_site or (planned or {}).get('candidate_id')
    pb = None
    if target is None:
        ranking, tied, ranking_record, pb = _rank_sites(structure, info, step, total_groups, attempt, config)
        if not ranking:
            raise WorkflowError('No accessible unmodified carboxyl group remains')
        candidate = by_id[ranking[0].candidate_id]
        row, selection = _selection_record(info, step, candidate, ranking, tied, replayed=False)
    else:
        if target not in by_id:
            raise WorkflowError(f'Site order step {step}: {target} is not an unmodified carboxyl group of the current structure')
        candidate, row = by_id[target], None
        ranking_record = dict(rule=site_selection.SITE_RULE, rows=[], unavailable=[],
                              followed=dict(site=target, source='site order file' if forced_site else 'plan'))
        selection = planned if forced_site is None else _selection_record(info, step, candidate, [], [], replayed=True)[1]
    _json(attempt / 'ranking.json', ranking_record, compact=True)
    library = require_validated_template(config.parameters_dir, candidate)
    LOG.info('Step %d: %s -> %s (score %s kBT)', step, candidate.candidate_id,
             candidate.target_spec['name'], 'n/a' if selection['score_kBT'] is None else format(selection['score_kBT'], '.6g'))
    final, system, mutation = _mutate(structure,info,candidate,library,config,reference,attempt/'minimum')
    final,protonation=_protonate(final,attempt/'protonation',config,reference,previous_protonation)
    final,system=_vacuum_system(final,config.parameters_dir,config.force_field)
    updated = inspect_structure(final)
    modified = sum(len(residue.modified_groups) for residue in updated.residues)
    if modified + len(updated.candidates) != total_groups:
        raise WorkflowError('Total independently targetable group count changed')
    checkpoint = attempt / 'checkpoint'
    marker = _save_checkpoint(final, system, checkpoint,
                              dict(step=step, modified_groups=modified, selected=asdict(candidate),
                                   score=asdict(row) if row else None, selection=selection, library_path=str(library.resolve()),
                                   library_sha256=_sha(library), mutation=mutation, PB=pb,
                                   field_artifacts={path.name: _sha(path) for path in (attempt / 'pb').iterdir() if path.is_file()}
                                                   if (attempt / 'pb').is_dir() else {},
                                   ranking_sha256=_sha(attempt / 'ranking.json'),
                                   protein_charge_e=float(updated.charges_e.sum()),
                                   protonation=_checkpoint_protonation(protonation),
                                   parameters_dir=str(Path(config.parameters_dir).resolve()),force_field=config.force_field),
                              formats=config.formats if export else None,force_field=config.force_field,
                              audit_directory=attempt/'protonation')
    return final, system, checkpoint, marker


def _warn_if_not_reproducible(config, replay):
    reproducible = config.engine != 'openmm' or config.platform == 'Reference' or (
        config.platform == 'CPU' and config.threads == 1)
    if config.relaxed_ranking and replay is None and not reproducible:
        LOG.warning('Sites are ranked on minimized structures, and OpenMM minimization on %s with %s is not '
                    'bit-for-bit repeatable. A repeated launch can choose another carboxylate order. Use CPU '
                    'with one thread, or replay a saved SITE_ORDER.csv with --site-order.',
                    config.platform, f'{config.threads} threads' if config.platform == 'CPU' else 'this device')


def run(config: WorkflowConfig):
    """Create or automatically resume one hash-verified progressive run."""
    signature = validate_inputs(config)
    replay = site_selection.read_site_order(config.site_order_path) if config.site_order_path is not None else None
    _warn_if_not_reproducible(config, replay)
    pdb_report=None
    if config.pdb_path is not None:
        from .preflight import check_pdb
        pdb_report=check_pdb(config.pdb_path)
        if not pdb_report['ok']:
            raise WorkflowError('PDB check failed: '+'; '.join(i['message'] for i in pdb_report['issues'] if i['severity']=='error'))
    root = Path(config.output_dir).resolve()
    new = not root.exists()
    if new:
        structure, system = _initial_structure(config, pdb_report=pdb_report)
        initial = inspect_structure(structure)
        modified = sum(len(residue.modified_groups) for residue in initial.residues)
        total = modified + len(initial.candidates)
        plan = stage_counts(total, config.percentages)
        if any(label != '0' and count < modified for label, count in plan):
            raise WorkflowError('A requested percentage is below the already modified input group count')
        zero_rounded = [label for label, count in plan if label != '0' and count == 0]
        if zero_rounded:
            LOG.warning(
                'Requested percentage(s) %s round to 0 modified groups out of %d carboxyl sites',
                ', '.join(f'{label}%' for label in zero_rounded), total,
            )
        reference = _native_reference(initial, config.restraint_atoms)
        root.mkdir(parents=True)
    with (root / '.run.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise WorkflowError('This output directory already has an active workflow') from exc
        internal = root / 'internal'
        baseline = internal / 'baseline'

        def site_plan():
            """Order of all substitutions of this run, ranked before any minimization."""
            if config.relaxed_ranking or replay is not None:
                return None
            return _plan_site_order(config, structure, reference, total, max(count for _, count in plan) - modified,
                                    internal / 'plan')

        if new:
            _json(root / 'RUN.json', signature)
            _json(root / 'REFERENCE.json', dict(positions=reference, total_groups=total,
                                               initial_modified_groups=modified, stages=plan,
                                               site_plan=site_plan()), compact=True)
        from .residue_library import export_residue_library
        export_residue_library(config.parameters_dir,root/'residue_templates')
        if not (baseline/'STEP_COMPLETE.json').is_file():
            if not new:
                structure,system=_initial_structure(config, pdb_report=pdb_report)
                initial=inspect_structure(structure)
                modified=sum(len(r.modified_groups) for r in initial.residues)
                total=modified+len(initial.candidates);plan=stage_counts(total,config.percentages)
                reference=_native_reference(initial, config.restraint_atoms)
                expected=dict(positions=reference,total_groups=total,initial_modified_groups=modified,stages=plan)
                if (root/'REFERENCE.json').exists():
                    # JSON turns tuple plan entries into lists; the site plan is kept as written.
                    stored={key:value for key,value in json.loads((root/'REFERENCE.json').read_text()).items() if key!='site_plan'}
                    if stored!=json.loads(json.dumps(expected)):
                        raise WorkflowError('Incomplete baseline source reference changed')
                else:_json(root/'REFERENCE.json',dict(expected,site_plan=site_plan()), compact=True)
            if baseline.exists():
                if baseline.is_symlink() or not baseline.is_dir():raise WorkflowError('Unsafe incomplete baseline')
                failed=_attempt_directory(internal/'partial_baselines',0)
                baseline.rename(failed/'checkpoint')
            attempt=_attempt_directory(internal/'baseline_attempts',0)
            baseline_audit=attempt/'protonation'
            baseline_minimum=None
            # The 0% reference is minimized in every protonation mode, like all later levels.
            LOG.info('Preparing baseline: %s restrained minimization with %s',config.engine,config.force_field)
            structure,baseline_minimum=_minimize(structure,config,_reference_positions(initial,reference),attempt/'minimum')
            structure,protonation=_protonate(structure,baseline_audit,config,reference)
            structure,system=_vacuum_system(structure,config.parameters_dir,config.force_field)
            initial=inspect_structure(structure)
            _save_checkpoint(structure, system, baseline, dict(step=0, modified_groups=modified,
                             reference_sha256=_sha(root / 'REFERENCE.json'),
                             template_hashes={name: _sha(Path(config.parameters_dir) / (name + '.lib')) for name in _used_templates(initial, config.parameters_dir)},
                             protein_charge_e=float(initial.charges_e.sum()),
                             protonation=_checkpoint_protonation(protonation),
                             baseline_minimization=baseline_minimum,force_field=config.force_field,
                             parameters_dir=str(Path(config.parameters_dir).resolve())),formats=config.formats,
                             force_field=config.force_field,audit_directory=baseline_audit,preflight=pdb_report)
        if not (baseline / 'STEP_COMPLETE.json').is_file():
            raise WorkflowError('Baseline is incomplete; preserved files require a new output directory')
        baseline_record = json.loads((baseline / 'STEP_COMPLETE.json').read_text())
        if _sha(root / 'REFERENCE.json') != baseline_record['reference_sha256']:
            raise WorkflowError('Native reference positions or percentage plan changed')
        reference_record = json.loads((root / 'REFERENCE.json').read_text())
        reference, total = reference_record['positions'], reference_record['total_groups']
        plan = [(label, int(count)) for label, count in reference_record['stages']]
        checkpoints = [baseline]
        steps_root = internal / 'steps'
        steps_root.mkdir(exist_ok=True)
        checkpoints.extend(path.parent for path in sorted(steps_root.glob('*/checkpoint/STEP_COMPLETE.json')))
        committed = {}
        for checkpoint in checkpoints:
            record = json.loads((checkpoint / 'STEP_COMPLETE.json').read_text())
            verify_artifacts(checkpoint, record['artifacts'])
            step = record['step']
            if step in committed:
                raise WorkflowError('Duplicate committed step; output history is ambiguous')
            for name, digest in record.get('template_hashes', {}).items():
                if _sha(Path(config.parameters_dir) / (name + '.lib')) != digest:
                    raise WorkflowError('A baseline residue library changed')
            if step:
                verify_artifacts(checkpoint.parent / 'pb', record['field_artifacts'])
                if _sha(checkpoint.parent / 'ranking.json') != record['ranking_sha256']:
                    raise WorkflowError('Committed APBS ranking changed')
                library = Path(record['library_path'])
                if not library.is_file() or _sha(library) != record['library_sha256']:
                    raise WorkflowError('A previously used residue library changed')
            committed[step] = (checkpoint, record)
        if sorted(committed) != list(range(max(committed) + 1)):
            raise WorkflowError('Committed step history has a gap')
        planned = reference_record.get('site_plan') or []
        if replay is None and not config.relaxed_ranking and reference_record.get('site_plan') is None:
            raise WorkflowError('The run record has no site plan')
        for number, (_, record) in committed.items():
            if number and replay is not None and number <= len(replay) and record['selection']['candidate_id'] != replay[number - 1]:
                raise WorkflowError(f'Committed step {number} differs from the site order file')
            if number and number <= len(planned) and record['selection']['candidate_id'] != planned[number - 1]['candidate_id']:
                raise WorkflowError(f'Committed step {number} differs from the site plan')
        # Reuse each historical checkpoint for the stage with its exact count.
        initial_count = reference_record['initial_modified_groups']
        maximum = max(count for _, count in plan)
        step = max(committed)
        latest, latest_record = committed[step]
        structure, system, _ = _read_checkpoint(latest)
        _used_templates(inspect_structure(structure), config.parameters_dir)
        for label, target in plan:
            target_step = 0 if label == '0' else target - initial_count
            if target_step in committed:
                checkpoint, record = committed[target_step]
                _export_stage(root, label, checkpoint, dict(requested_percent=label,
                              modified_groups=record['modified_groups'], total_carboxyl_groups=total, step=target_step))
        if replay is not None and len(replay) < maximum - initial_count:
            LOG.warning('The site order file lists %d steps; later steps follow the ranking rule', len(replay))
        # Exports (and their round-trip validation) are only needed where a stage is published.
        stage_steps = {target - initial_count for label, target in plan if label != '0'}
        while initial_count + step < maximum:
            info = inspect_structure(structure)
            structure, system, latest, latest_record = _one_step(
                structure,info,step+1,total,steps_root,config,reference,
                previous_protonation=latest_record.get('protonation',{}).get('history',{}),
                export=config.export_every_step or step+1 in stage_steps,
                forced_site=replay[step] if replay is not None and step < len(replay) else None,
                planned=planned[step] if step < len(planned) else None)
            step += 1
            committed[step] = (latest, latest_record)
            _write_site_order(root, committed)
            # Publish reached stages immediately, even if a later template is pending.
            for label, target in plan:
                if label != '0' and target == initial_count + step:
                    _export_stage(root, label, latest, dict(requested_percent=label, modified_groups=target,
                                  total_carboxyl_groups=total, step=step))
        for label, target in plan:
            target_step = 0 if label == '0' else target - initial_count
            checkpoint, record = committed[target_step]
            _export_stage(root, label, checkpoint, dict(requested_percent=label,
                          modified_groups=record['modified_groups'], total_carboxyl_groups=total, step=target_step))
        if step:
            _write_site_order(root, committed)
        completed = dict(total_carboxyl_groups=total, final_modified_groups=initial_count + step,
                         stages=[label for label, _ in plan], last_checkpoint=str(latest.relative_to(root)))
        if not (root / 'RUN_COMPLETE.json').exists():
            _json(root / 'RUN_COMPLETE.json', completed)
        return completed
