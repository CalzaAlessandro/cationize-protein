"""End-to-end behaviour on the bundled peptide: baseline, selective exports, tie reporting."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

from cationize_protein import cli

PEPTIDE = Path(__file__).resolve().parents[1]/'examples/pdb_checks/reference_peptide.pdb'


class RunBehaviourTests(unittest.TestCase):
    def run_peptide(self, output, *extra):
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            return cli.main(['run', '--pdb', str(PEPTIDE), '--output', str(output), '--engine', 'openmm',
                             '--solver', 'coulomb', '--force-field', 'ff14SB', '--percentages', '100', *extra])

    def test_fixed_protonation_baseline_is_minimized_and_only_stages_are_exported(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)/'series'
            self.assertEqual(self.run_peptide(output, '--protonation', 'fixed'), 0)
            baseline = json.loads((output/'internal/baseline/STEP_COMPLETE.json').read_text())
            self.assertIsNotNone(baseline['baseline_minimization'])
            steps = sorted((output/'internal/steps').glob('*/checkpoint'))
            self.assertEqual([(step/'exports').is_dir() for step in steps], [False, False, True])
            self.assertTrue((output/'100/exports/system.parm7').is_file())
            ranking = json.loads(next((output/'internal/steps').glob('000001_*/ranking.json')).read_text())
            self.assertEqual(ranking['tied_at_top'][0], ranking['rows'][0]['candidate_id'])
            saved = (output/'run.toml').read_text()
            self.assertIn('protonation = "fixed"', saved)
            # The saved file reproduces the settings and therefore resumes the same run.
            with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli.main(['run', '--config', str(output/'run.toml')]), 0)

    def test_hydrogen_placement_is_identical_between_runs(self):
        from cationize_protein.resources import default_parameters
        from cationize_protein.workflow import _pdb_structure
        with tempfile.TemporaryDirectory() as tmp:
            heavy = Path(tmp)/'heavy.pdb'
            heavy.write_text(''.join(line + '\n' for line in PEPTIDE.read_text().splitlines()
                                     if not (line.startswith('ATOM') and line[12:16].strip().lstrip('123').startswith('H'))))
            self.assertLess(heavy.stat().st_size, PEPTIDE.stat().st_size)
            first, _ = _pdb_structure(heavy, default_parameters())
            second, _ = _pdb_structure(heavy, default_parameters())
            self.assertEqual(first.coordinates.tolist(), second.coordinates.tolist())

    def test_export_every_step_keeps_intermediate_exports(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)/'series'
            self.assertEqual(self.run_peptide(output, '--export-every-step', '--threads', '2'), 0)
            steps = sorted((output/'internal/steps').glob('*/checkpoint'))
            self.assertEqual([(step/'exports').is_dir() for step in steps], [True, True, True])
            self.assertEqual(json.loads((output/'RUN.json').read_text())['threads'], 2)


if __name__ == '__main__':
    unittest.main()
