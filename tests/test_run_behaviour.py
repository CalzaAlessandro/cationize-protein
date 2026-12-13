"""End-to-end behaviour on the bundled peptide: baseline, selective exports, tie reporting."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

from cationize_protein import cli
from cationize_protein.site_selection import read_site_order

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
            ranking = json.loads((output/'internal/plan/000001/ranking.json').read_text())
            self.assertEqual(ranking['rule'], 'accessible-boltzmann-v1')
            self.assertNotIn('tied_at_top', ranking)
            self.assertEqual(read_site_order(output/'SITE_ORDER.csv')[0], ranking['rows'][0]['candidate_id'])
            followed = json.loads(next((output/'internal/steps').glob('000001_*/ranking.json')).read_text())
            self.assertEqual(followed['followed']['source'], 'plan')
            self.assertEqual(len(json.loads((output/'REFERENCE.json').read_text())['site_plan']), 3)
            saved = (output/'run.toml').read_text()
            self.assertIn('protonation = "fixed"', saved)
            # The saved file reproduces the settings and therefore resumes the same run.
            with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli.main(['run', '--config', str(output/'run.toml')]), 0)

    def test_two_launches_give_the_same_site_order_and_a_saved_order_replays_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second, replay = (Path(tmp)/name for name in ('first', 'second', 'replay'))
            self.assertEqual(self.run_peptide(first), 0)
            self.assertEqual(self.run_peptide(second), 0)
            self.assertEqual((first/'SITE_ORDER.csv').read_bytes(), (second/'SITE_ORDER.csv').read_bytes())
            order = read_site_order(first/'SITE_ORDER.csv')
            self.assertEqual(len(order), 3)
            reverse = Path(tmp)/'reverse.csv'
            reverse.write_text('step,candidate_id\n' + ''.join(f'{n},{site}\n' for n, site in enumerate(order[::-1], 1)))
            self.assertEqual(self.run_peptide(replay, '--site-order', str(reverse)), 0)
            self.assertEqual(read_site_order(replay/'SITE_ORDER.csv'), order[::-1])
            self.assertEqual((replay/'SITE_ORDER.csv').read_text().count(',yes\n'), 3)
            # A different order file is a different run, so the folder is not silently reused.
            self.assertEqual(self.run_peptide(replay), 1)

    def test_replay_rejects_a_site_that_is_not_available_and_ranks_after_a_short_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference = Path(tmp)/'reference'
            self.assertEqual(self.run_peptide(reference), 0)
            order = read_site_order(reference/'SITE_ORDER.csv')
            repeated = Path(tmp)/'repeated.csv'
            repeated.write_text(f'step,candidate_id\n1,{order[0]}\n2,missing:site\n')
            self.assertEqual(self.run_peptide(Path(tmp)/'bad', '--site-order', str(repeated)), 1)
            short = Path(tmp)/'short.csv'
            short.write_text(f'step,candidate_id\n1,{order[0]}\n')
            self.assertEqual(self.run_peptide(Path(tmp)/'short', '--site-order', str(short)), 0)
            result = read_site_order(Path(tmp)/'short/SITE_ORDER.csv')
            self.assertEqual((result[0], sorted(result)), (order[0], sorted(order)))

    def test_default_order_is_planned_before_minimization_and_flag_ranks_on_relaxed_structures(self):
        with tempfile.TemporaryDirectory() as tmp:
            planned, threaded, relaxed = (Path(tmp)/name for name in ('planned', 'threaded', 'relaxed'))
            self.assertEqual(self.run_peptide(planned), 0)
            self.assertEqual(self.run_peptide(threaded, '--threads', '2'), 0)
            # The plan does not depend on the minimizer settings.
            self.assertEqual(read_site_order(planned/'SITE_ORDER.csv'), read_site_order(threaded/'SITE_ORDER.csv'))
            self.assertNotIn(',,', (planned/'SITE_ORDER.csv').read_text().splitlines()[1])
            self.assertTrue((planned/'internal/plan/000003/ranking.json').is_file())
            self.assertEqual(self.run_peptide(relaxed, '--relaxed-ranking'), 0)
            self.assertFalse((relaxed/'internal/plan').exists())
            ranking = json.loads(next((relaxed/'internal/steps').glob('000001_*/ranking.json')).read_text())
            self.assertTrue(ranking['rows'])
            self.assertEqual(json.loads((relaxed/'RUN.json').read_text())['site_selection']['ranking'], 'relaxed')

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

    def test_custom_human_site_order_text_and_csv_run_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp)/'ref'
            self.assertEqual(self.run_peptide(ref, '--protonation', 'fixed'), 0)
            rows = [line.split(',') for line in (ref/'SITE_ORDER.csv').read_text().splitlines()[1:]]
            reversed_rows = rows[::-1]
            txt = Path(tmp)/'custom.txt'
            txt.write_text(
                '# Custom experimental site order\n'
                + ''.join(f'{row[2]}:{row[4]}{row[3]}:{row[5]}\n' for row in reversed_rows)
            )
            out_txt = Path(tmp)/'out_txt'
            self.assertEqual(self.run_peptide(out_txt, '--protonation', 'fixed', '--site-order', str(txt)), 0)
            self.assertEqual(read_site_order(out_txt/'SITE_ORDER.csv'), [row[1] for row in reversed_rows])
            self.assertEqual((out_txt/'SITE_ORDER.csv').read_text().count(',yes\n'), len(reversed_rows))
            # Resuming with the same custom text file succeeds cleanly.
            self.assertEqual(self.run_peptide(out_txt, '--protonation', 'fixed', '--site-order', str(txt)), 0)
            # Custom CSV (chain,residue,group) also works end-to-end.
            custom_csv = Path(tmp)/'custom.csv'
            custom_csv.write_text(
                'chain,residue,group\n'
                + ''.join(f'{row[2]},{row[3]},{row[5]}\n' for row in reversed_rows)
            )
            out_csv = Path(tmp)/'out_csv'
            self.assertEqual(self.run_peptide(out_csv, '--protonation', 'fixed', '--site-order', str(custom_csv)), 0)
            self.assertEqual(read_site_order(out_csv/'SITE_ORDER.csv'), [row[1] for row in reversed_rows])
            # Invalid entry fails before creating the output directory.
            bad_txt = Path(tmp)/'bad.txt'
            bad_txt.write_text('A:999\n')
            out_bad = Path(tmp)/'out_bad'
            self.assertEqual(self.run_peptide(out_bad, '--protonation', 'fixed', '--site-order', str(bad_txt)), 1)
            self.assertFalse(out_bad.exists())


if __name__ == '__main__':
    unittest.main()
