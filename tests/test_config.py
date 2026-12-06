"""TOML settings, flag precedence and the new run options."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cationize_protein import cli
from cationize_protein.config import load_config

ROOT = Path(__file__).resolve().parents[1]


class ConfigTests(unittest.TestCase):
    def captured(self, argv):
        """Return the WorkflowConfig the CLI would run, without computing anything."""
        seen = {}
        def fake_run(config):
            seen['config'] = config
            return dict(final_modified_groups=0, total_carboxyl_groups=0, stages=['0'])
        with patch.object(cli, 'run', side_effect=fake_run), contextlib.redirect_stderr(io.StringIO()), \
             contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cli.main(argv), 0)
        return seen['config']

    def test_template_round_trips_and_explicit_flags_override_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'run.toml'
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli.main(['run', '--init-config', str(path)]), 0)
            template = path.read_text()
            self.assertIn('platform = "auto"', template)
            self.assertIn('threads = "auto"', template)
            self.assertIn('restraint_atoms = "backbone"', template)
            text = (template.replace('ph = 7.4', 'ph = 6.5')
                    .replace('threads = "auto"', 'threads = 4')
                    .replace('relaxed_ranking = false', 'relaxed_ranking = true'))
            path.write_text(text)
            config = self.captured(['run', '--config', str(path), '--platform', 'CPU'])
            self.assertEqual((config.pH, config.threads, config.solver, config.sphere_radius_A), (6.5, 4, 'coulomb', 5.0))
            self.assertTrue(config.relaxed_ranking)
            self.assertEqual(config.pdb_path, (Path(tmp)/'prepared/protein.pdb').resolve())
            self.assertEqual(config.percentages, ('25', '50', '75', '100'))
            config = self.captured(['run', '--config', str(path), '--ph', '5', '--pdb', 'other.pdb',
                                    '--grid-spacing', '0.5', '--sphere-radius', '4',
                                    '--export-every-step', '--no-relaxed-ranking', '--restraint-atoms', 'heavy'])
            self.assertEqual((config.pH, config.threads, config.pdb_path), (5.0, 4, Path('other.pdb')))
            self.assertEqual((config.sampling_spacing_A, config.sphere_radius_A, config.export_every_step), (0.5, 4.0, True))
            self.assertFalse(config.relaxed_ranking)
            self.assertEqual(config.restraint_atoms, 'heavy')

    def test_resolved_settings_can_be_saved_and_reloaded(self):
        with tempfile.TemporaryDirectory() as tmp:
            saved = Path(tmp)/'resolved.toml'
            first = self.captured(['run', '--pdb', str(ROOT/'examples/pdb_checks/reference_peptide.pdb'),
                                   '--output', str(Path(tmp)/'series'), '--engine', 'openmm', '--solver', 'coulomb',
                                   '--force-field', 'ff14SB', '--percentages', '10', '100',
                                   '--write-config', str(saved)])
            second = self.captured(['run', '--config', str(saved)])
            self.assertEqual(second.percentages, first.percentages)
            self.assertEqual(second.pdb_path, first.pdb_path.resolve())
            self.assertEqual(second.output_dir, first.output_dir.resolve())
            self.assertEqual(second.parameters_dir, first.parameters_dir.resolve())

    def test_unknown_keys_wrong_types_and_bad_choices_are_errors(self):
        choices = {'solver': ('coulomb', 'apbs'), 'restraint_atoms': ('backbone', 'heavy')}
        for text, message in [('[chemistry]\npH = 7\n', 'Unknown configuration key'),
                              ('[minimization]\nthreads = "4"\n', 'wrong type'),
                              ('[output]\npercentages = ["bad"]\n', 'wrong type'),
                              ('[minimization]\nrestraint_atoms = "sidechain"\n', 'not one of'),
                              ('[electrostatics]\nsolver = "pb"\n', 'not one of')]:
            with self.subTest(text=text), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/'bad.toml'
                path.write_text(text)
                with self.assertRaisesRegex(ValueError, message):
                    load_config(path, choices)

    def test_portable_relative_paths_and_string_percentages_round_trip(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            saved = root / 'nested' / 'resolved.toml'
            first = self.captured([
                'run', '--pdb', str(ROOT / 'examples/pdb_checks/reference_peptide.pdb'),
                '--output', str(root / 'series'), '--platform', 'CPU', '--threads', '2',
                '--write-config', str(saved),
            ])
            text = saved.read_text()
            self.assertIn('directory = "../series"', text)
            text = text.replace('percentages = [25, 50, 75, 100]', 'percentages = ["25", "100"]')
            saved.write_text(text)
            second = self.captured(['run', '--config', str(saved)])
            self.assertEqual(second.output_dir, first.output_dir.resolve())
            self.assertEqual(second.percentages, ('25', '100'))

    def test_input_and_output_are_still_required(self):
        for argv in (['run'], ['run', '--pdb', 'a.pdb'], ['run', '--output', 'x']):
            with self.subTest(argv=argv), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    cli.main(argv)


if __name__ == '__main__':
    unittest.main()
