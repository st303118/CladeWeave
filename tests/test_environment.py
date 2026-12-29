import io
import subprocess
import sys
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_environment as env


class ToolChecks(unittest.TestCase):
    def setUp(self):
        out = redirect_stdout(io.StringIO())
        out.__enter__()
        self.addCleanup(out.__exit__, None, None, None)

    @patch.object(env.shutil, 'which', return_value=None)
    def test_missing_commands_together(self, which):
        with self.assertRaises(SystemExit) as error:
            env.check()
        for name in ('Rscript', 'salmon', 'diamond', 'minimap2'):
            self.assertIn(name, str(error.exception))
        self.assertNotIn('Trinity', str(error.exception))

    @patch.object(env.shutil, 'which', side_effect=lambda name: name)
    @patch.object(env.subprocess, 'run')
    def test_trinity_sees_path_python(self, run, which):
        run.side_effect = [subprocess.CompletedProcess([], 1, '', 'missing numpy'),
                           subprocess.CompletedProcess([], 0, 'ready', '')]
        with self.assertRaisesRegex(SystemExit, 'Trinity needs NumPy'):
            env.check(raw=True)
        self.assertEqual(run.call_args_list[0].args[0][0], 'python3')
        self.assertIn('import numpy', run.call_args_list[0].args[0][-1])

    @patch.object(env.shutil, 'which', side_effect=lambda name: name)
    @patch.object(env.subprocess, 'run')
    def test_r_package_failure(self, run, which):
        run.return_value = subprocess.CompletedProcess([], 1, '', 'statmod unavailable')
        with self.assertRaisesRegex(SystemExit, 'statmod unavailable'):
            env.check()

    @patch.object(env.shutil, 'which', side_effect=lambda name: name)
    @patch.object(env.subprocess, 'run')
    def test_preassembled_needs_no_trinity(self, run, which):
        run.return_value = subprocess.CompletedProcess([], 0, 'ready', '')
        env.check()
        self.assertEqual(run.call_count, 1)
        self.assertEqual(run.call_args.args[0][0], 'Rscript')
        self.assertNotIn('Trinity', [c.args[0] for c in which.call_args_list])
