"""Direct runtime defaults, saved settings precedence, and safe resume checks."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from cationize_protein import cli


class RuntimeChoiceTests(unittest.TestCase):
    def arguments(self, output, *options):
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                return cli.parser().parse_args([
                    'run', '--pdb', 'native.pdb', '--output', str(output), *options])
        except SystemExit:
            self.fail('A run must accept the default probe without physics flags')

    def test_probe_and_execution_defaults_are_explicit(self):
        args = self.arguments('out')
        self.assertEqual(args.probe_radius, 1.369)
        self.assertEqual(args.platform, 'auto')
        self.assertEqual(args.threads, 'auto')
        self.assertEqual(args.restraint_atoms, 'backbone')
        self.assertEqual(self.arguments('out', '--probe-radius', '1.5').probe_radius, 1.5)

    def test_fresh_run_defaults_need_only_the_python_runtime(self):
        args = self.arguments('out')
        with patch.object(cli.sys.stdin, 'isatty', return_value=False):
            selected = cli.run_choices(args, {}, Path('.'))
        self.assertEqual(selected, {'engine': 'openmm', 'solver': 'coulomb', 'force_field': 'ff14SB'})

    def test_fresh_terminal_run_uses_python_defaults_without_prompting(self):
        args = self.arguments('out')
        with patch.object(cli.sys.stdin, 'isatty', return_value=True), \
             patch('builtins.input', side_effect=AssertionError('Unexpected interactive prompt')), \
             contextlib.redirect_stdout(io.StringIO()):
            selected = cli.run_choices(args, {}, Path('.'))
        self.assertEqual(selected, {'engine': 'openmm', 'solver': 'coulomb', 'force_field': 'ff14SB'})

    def test_resuming_an_apbs_run_retains_its_original_solver(self):
        from dataclasses import replace
        from test_workflow import WorkflowTests
        from cationize_protein.workflow import validate_inputs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = replace(WorkflowTests().config(root), solver='apbs')
            original = validate_inputs(config)
            output = config.output_dir
            output.mkdir()
            content = json.dumps(original)
            (output / 'RUN.json').write_text(content)
            with patch.object(cli.sys.stdin, 'isatty', return_value=False):
                selected = cli.run_choices(self.arguments(output), {'solver': 'coulomb'}, root)
            self.assertEqual(selected['solver'], 'apbs')
            resumed = replace(config, **selected)
            self.assertEqual(validate_inputs(resumed), original)
            self.assertEqual((output / 'RUN.json').read_text(), content)

    def test_explicit_flags_override_saved_defaults_without_writing_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.arguments(root / 'out', '--engine', 'openmm', '--solver', 'coulomb',
                                  '--force-field', 'ff19SB')
            with patch.object(cli.sys.stdin, 'isatty', return_value=True), \
                 patch('builtins.input', side_effect=AssertionError('Unexpected prompt')):
                selected = cli.run_choices(args, {'force_field': 'ff14SB'}, root)
            self.assertEqual(selected, {'engine': 'openmm', 'solver': 'coulomb', 'force_field': 'ff19SB'})
            self.assertEqual(list(root.iterdir()), [])

    def test_noninteractive_execution_uses_saved_choices(self):
        args = self.arguments('out')
        stored = {'engine': 'sander', 'solver': 'pbsa', 'force_field': 'ff99SBildn'}
        with patch.object(cli.sys.stdin, 'isatty', return_value=False), \
             patch('builtins.input', side_effect=AssertionError('Unexpected prompt')):
            selected = cli.run_choices(args, stored, Path('.'))
        self.assertEqual(selected, stored)

    def test_resume_recovers_original_choices_instead_of_changed_installation_defaults(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            output = root / 'out'
            output.mkdir()
            original = {'schema_version': 2, 'engine': 'sander', 'solver': 'pbsa', 'force_field': 'ff19SB'}
            content = json.dumps(original)
            (output / 'RUN.json').write_text(content)
            args = self.arguments(output)
            with patch.object(cli.sys.stdin, 'isatty', return_value=True), \
                 patch('builtins.input', side_effect=AssertionError('A resume must not prompt')):
                selected = cli.run_choices(args, {'engine': 'openmm', 'solver': 'apbs', 'force_field': 'ff14SB'}, root)
            self.assertEqual(selected, {'engine': 'sander', 'solver': 'pbsa', 'force_field': 'ff19SB'})
            self.assertEqual((output / 'RUN.json').read_text(), content)

    def test_unknown_saved_choice_is_rejected(self):
        args = self.arguments('out')
        with self.assertRaisesRegex(ValueError, 'Unknown saved solver'):
            cli.run_choices(args, {'engine': 'openmm', 'solver': 'unknown', 'force_field': 'ff14SB'}, Path('.'))


if __name__ == '__main__':
    unittest.main()
