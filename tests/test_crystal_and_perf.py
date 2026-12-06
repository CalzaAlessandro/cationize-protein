"""Regression and performance tests for crystal fidelity, optimization, and CLI hygiene."""
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cationize_protein import builder, cli, minimization, workflow
from cationize_protein.electrostatics import APBSConfig
from cationize_protein.exports import export_system
from cationize_protein.preparation import prepare_pdb
from cationize_protein.preflight import check_pdb
from cationize_protein.resources import default_parameters
from cationize_protein.topology import inspect_structure

ROOT = Path(__file__).resolve().parents[1]
PEPTIDE = ROOT / 'examples' / 'pdb_checks' / 'reference_peptide.pdb'


class CrystalFidelityAndPerfTests(unittest.TestCase):
    def test_distorted_xh_bond_repair_preserves_exact_heavy_atom_coordinates(self):
        typed, _ = workflow._pdb_structure(PEPTIDE, default_parameters())
        before_xyz = np.array(typed.coordinates, copy=True)
        heavy = np.array([a.atomic_number != 1 for a in typed.atoms], dtype=bool)
        # Move one backbone/sidechain hydrogen far away so X-H distance exceeds 1.50 A.
        h_idx = next(a.idx for a in typed.atoms if a.atomic_number == 1)
        broken_xyz = np.array(before_xyz, copy=True)
        broken_xyz[h_idx] += np.array([2.2, 0.0, 0.0])
        typed.coordinates = broken_xyz
        with self.assertRaisesRegex(workflow.WorkflowError, 'Invalid covalent geometry'):
            workflow._geometry(inspect_structure(typed))
        repaired = workflow._repair_bad_xh_bonds(typed, default_parameters(), 'ff14SB')
        np.testing.assert_array_equal(repaired.coordinates[heavy], before_xyz[heavy])
        report = workflow._geometry(inspect_structure(repaired))
        self.assertGreaterEqual(report['min_bond_A'], 0.65)
        self.assertLessEqual(report['max_bond_A'], 2.5)
        xh_dists = [
            float(np.linalg.norm(repaired.coordinates[b.atom1.idx] - repaired.coordinates[b.atom2.idx]))
            for b in repaired.bonds
            if b.atom1.atomic_number == 1 or b.atom2.atomic_number == 1
        ]
        self.assertTrue(all(0.8 <= d <= 1.3 for d in xh_dists), xh_dists)

    def test_initial_histidines_falls_back_to_relaxed_copy_while_keeping_crystal_heavy_atoms(self):
        from test_initial_histidines import InitialHistidineTests
        from cationize_protein import protonation

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = InitialHistidineTests().source(root, 'HIE', hydrogens=False)
            real_calc = protonation.calculate
            calls = {'count': 0}

            def flaky_calc(structure, output_dir, *, pH=7.4, fixed=False):
                calls['count'] += 1
                if calls['count'] == 1:
                    raise protonation.ProtonationError('simulated crystal heavy contact')
                return real_calc(structure, output_dir, pH=pH, fixed=fixed)

            with patch('cationize_protein.protonation.calculate', side_effect=flaky_calc):
                report = prepare_pdb(source, root / 'prepared')
            self.assertGreaterEqual(calls['count'], 2)
            self.assertTrue(report['ok'])
            before_heavy = {
                (r['ordinal'], a['name']): a['coordinates_A']
                for r in check_pdb(source)['residues'] for a in r['atoms'] if not a['hydrogen']
            }
            after_heavy = {
                (r['ordinal'], a['name']): a['coordinates_A']
                for r in check_pdb(root / 'prepared' / 'protein.pdb')['residues']
                for a in r['atoms'] if not a['hydrogen']
            }
            self.assertEqual(before_heavy, after_heavy)

    def test_multimer_pdb_numbering_and_insertion_codes_preserved_and_conflict_falls_back_cleanly(self):
        import parmed as pmd

        typed, _ = workflow._pdb_structure(PEPTIDE, default_parameters())
        self.assertEqual(len(typed.residues), 3)
        for res, (chain, num, ins) in zip(typed.residues, [('B', 101, ''), ('B', 101, 'A'), ('C', 52, 'B')]):
            res.chain = chain
            res.number = num
            res.insertion_code = ins
        pdb_text, manifest = builder.export_mutation_pdb(typed)
        self.assertFalse(manifest['renumbered'])
        parsed = pmd.formats.PDBFile.parse(io.StringIO(pdb_text), skip_bonds=True)
        self.assertEqual(
            [(r.chain, r.number, r.insertion_code) for r in parsed.residues],
            [('B', 101, ''), ('B', 101, 'A'), ('C', 52, 'B')],
        )
        with tempfile.TemporaryDirectory() as tmp:
            exp_dir = Path(tmp) / 'exports'
            export_system(typed, exp_dir, formats=('amber',))
            exp_parsed = pmd.formats.PDBFile.parse(str(exp_dir / 'protein.pdb'), skip_bonds=True)
            self.assertEqual(
                [(r.chain, r.number, r.insertion_code) for r in exp_parsed.residues],
                [('B', 101, ''), ('B', 101, 'A'), ('C', 52, 'B')],
            )
        # Duplicate (chain, number, inscode) triggers clean sequential renumbering with blank inscodes.
        typed.residues[0].chain = 'B'
        typed.residues[0].number = 101
        typed.residues[0].insertion_code = 'A'
        fallback_text, fallback_manifest = builder.export_mutation_pdb(typed)
        self.assertTrue(fallback_manifest['renumbered'])
        fallback_parsed = pmd.formats.PDBFile.parse(io.StringIO(fallback_text), skip_bonds=True)
        self.assertEqual(
            [(r.chain, r.number, r.insertion_code) for r in fallback_parsed.residues],
            [('B', 1, ''), ('B', 2, ''), ('C', 3, '')],
        )

    def test_restraint_atoms_heavy_anchors_native_sidechains_relative_to_backbone_only(self):
        typed, _ = workflow._pdb_structure(PEPTIDE, default_parameters())
        info = inspect_structure(typed)
        backbone_idx = workflow._restraint_indices(info, 'backbone')
        heavy_idx = workflow._restraint_indices(info, 'heavy')
        self.assertLess(len(backbone_idx), len(heavy_idx))
        self.assertTrue(set(backbone_idx) < set(heavy_idx))
        ref_heavy = workflow._native_reference(info, 'heavy')
        self.assertIn('2|CG', ref_heavy)
        # Displace GLU 2 sidechain by a rigid torsion rotation (preserving covalent geometry),
        # and verify heavy restraint pulls it tightly back relative to backbone-only restraint.
        from cationize_protein import sterics

        cb = info.residues[1].native_atom_indices['CB']
        cg = info.residues[1].native_atom_indices['CG']
        od1 = info.residues[1].native_atom_indices['OD1']
        rot = sterics.derive_rotations(
            info.bonds, [sterics.RotatableBond(cb, cg)],
            [str(a.residue_ordinal) for a in info.atoms],
            protected_atoms=info.protected_atoms,
        )[0]
        rotated_xyz = sterics._rotate(info.coordinates, rot, 120)
        perturbed_bb = typed.copy(cls=type(typed))
        perturbed_heavy = typed.copy(cls=type(typed))
        perturbed_bb.coordinates = rotated_xyz
        perturbed_heavy.coordinates = rotated_xyz
        min_bb, _ = minimization.minimize(
            perturbed_bb, default_parameters(),
            reference_positions=workflow._reference_positions(info, workflow._native_reference(info, 'backbone')),
            restraint_indices=backbone_idx, platform='CPU', threads=1,
        )
        min_heavy, rec = minimization.minimize(
            perturbed_heavy, default_parameters(),
            reference_positions=workflow._reference_positions(info, ref_heavy),
            restraint_indices=heavy_idx, platform='CPU', threads=1,
        )
        self.assertEqual(rec['restraint_atom_count'], len(heavy_idx))
        drift_bb = float(np.linalg.norm(min_bb.coordinates[od1] - np.array(ref_heavy['2|OD1'])))
        drift_heavy = float(np.linalg.norm(min_heavy.coordinates[od1] - np.array(ref_heavy['2|OD1'])))
        self.assertGreater(drift_bb, 0.25)
        self.assertLess(drift_heavy, 0.05)
        self.assertIn('6', minimization.group_restraints(heavy_idx, 10.0))

    def test_incremental_coulomb_plan_matches_naive_full_recomputation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = workflow.WorkflowConfig(
                output_dir=root / 'out',
                parameters_dir=default_parameters(),
                apbs=APBSConfig(executable='not-used'),
                probe_radius_A=1.369,
                pdb_path=PEPTIDE,
                solver='coulomb',
                protonation='fixed',
                percentages=('100',),
            )
            structure, _ = workflow._initial_structure(cfg)
            info = inspect_structure(structure)
            reference = workflow._native_reference(info, cfg.restraint_atoms)
            total = len(info.candidates)
            inc_dir = root / 'inc_plan'
            selections = workflow._plan_site_order(cfg, structure, reference, total, total, inc_dir)

            # Recompute naive full _rank_sites on identical mutations for comparison.
            naive_struct = structure
            naive_dir = root / 'naive_plan'
            for step in range(1, total + 1):
                n_info = inspect_structure(naive_struct)
                attempt = naive_dir / f'{step:06d}'
                attempt.mkdir(parents=True)
                ranking, _, _, _ = workflow._rank_sites(naive_struct, n_info, step, total, attempt, cfg)
                inc_ranking = json.loads((inc_dir / f'{step:06d}' / 'ranking.json').read_text())
                self.assertEqual(
                    [r['candidate_id'] for r in inc_ranking['rows']],
                    [r.candidate_id for r in ranking],
                )
                for r_inc, r_naive in zip(inc_ranking['rows'], ranking):
                    self.assertLess(abs(r_inc['score_kBT'] - r_naive.score_kBT), 1e-10)
                self.assertEqual(selections[step - 1]['candidate_id'], ranking[0].candidate_id)
                cand = {c.candidate_id: c for c in n_info.candidates}[ranking[0].candidate_id]
                naive_struct, _, _ = workflow._mutate(
                    naive_struct, n_info, cand,
                    workflow.require_validated_template(cfg.parameters_dir, cand),
                    cfg, reference, relax=False,
                )

    def test_exports_merge_dihedral_types_compact_json_and_reference_fallback(self):
        import parmed as pmd
        from cationize_protein import exports

        typed, system = workflow._pdb_structure(PEPTIDE, default_parameters())
        with tempfile.TemporaryDirectory() as tmp:
            exp_dir = Path(tmp) / 'exports'
            record = export_system(typed, exp_dir, formats=('amber',))
            self.assertTrue(record['exports']['amber']['validation']['passed'])
            parm = pmd.load_file(str(exp_dir / 'system.parm7'))
            self.assertLessEqual(len(parm.dihedral_types), len(typed.dihedrals))
            params_lines = (exp_dir / 'PARAMETERS.json').read_text().splitlines()
            self.assertEqual(len(params_lines), 1)
            reloaded = pmd.load_file(str(exp_dir / 'system.parm7'), xyz=str(exp_dir / 'system.rst7'))

            real_sp = exports._single_point

            def noisy_cpu(sys_arg, xyz_arg, *, platform_name='CPU'):
                e, f = real_sp(sys_arg, xyz_arg, platform_name=platform_name)
                if platform_name == 'CPU' and sys_arg is not system:
                    return e + 10.0, f + 5.0
                return e, f

            with patch('cationize_protein.exports._single_point', side_effect=noisy_cpu):
                checked = exports._validate(typed, system, reloaded)
            self.assertTrue(checked['passed'])
            self.assertLess(checked['vacuum_energy_error_kJ_mol'], 0.005)

    def test_wheel_project_root_and_quickstart_from_outside_repo(self):
        with patch.object(cli, '__file__', '/opt/venv/lib/python3.12/site-packages/cationize_protein/cli.py'):
            self.assertEqual(cli._project_root({}), Path.cwd())
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / 'qs_out'
            res = subprocess.run(
                [sys.executable, str(ROOT / 'examples' / 'quickstart' / 'run_quickstart.py'),
                 '--output-dir', str(out_dir)],
                cwd=tmp, capture_output=True, text=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr + res.stdout)
            self.assertTrue((out_dir / '100' / 'exports' / 'system.parm7').is_file())

    def test_packaging_metadata_and_conda_manifests_are_complete(self):
        import tomllib

        meta = tomllib.loads((ROOT / 'pyproject.toml').read_text())
        self.assertEqual(meta['project']['readme'], 'README.md')
        self.assertIn('Repository', meta['project']['urls'])
        self.assertTrue((ROOT / 'MANIFEST.in').is_file())
        env_core = (ROOT / 'environment.yml').read_text()
        self.assertEqual(env_core.splitlines()[0], 'name: cationize-protein')
        for pkg in ('openmm', 'pdbfixer', 'parmed', 'propka', 'numpy', 'scipy', 'git+https://github.com/'):
            self.assertIn(pkg, env_core)
        env_full = (ROOT / 'environment-full.yml').read_text()
        self.assertEqual(env_full.splitlines()[0], 'name: cationize-protein-full')
        for pkg in ('ambertools', 'apbs', 'rdkit', 'openmm'):
            self.assertIn(pkg, env_full)


if __name__ == '__main__':
    unittest.main()
