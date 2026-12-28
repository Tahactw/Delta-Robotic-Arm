"""config_check.py function definitions vs CONTROL.md anchors parity (#2595)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FUNC_NAMES = ['read_text', 'search_one', 'parse_run_sh', 'parse_readme', 'parse_runbook', 'parse_world', 'close', 'run_checks', 'main', 'add', 'failures', 'warnings', 'floats']


def func_names(script):
    return [n.name
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]


def errors(script, doc):
    errs = []
    if func_names(script) != FUNC_NAMES:
        errs.append(f"func names drifted: {func_names(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\ndef _q():\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
