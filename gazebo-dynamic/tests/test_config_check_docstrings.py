"""config_check.py docstrings vs CONTROL.md anchors parity (#2895)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DOCSTRINGS = [('Module', '<module>', 764), ('ClassDef', 'Report', None), ('ClassDef', 'ParseError', 56), ('FunctionDef', 'read_text', None), ('FunctionDef', 'search_one', None), ('FunctionDef', 'parse_run_sh', None), ('FunctionDef', 'parse_readme', None), ('FunctionDef', 'parse_runbook', None), ('FunctionDef', 'parse_world', None), ('FunctionDef', 'close', None), ('FunctionDef', 'run_checks', None), ('FunctionDef', 'main', None), ('FunctionDef', 'add', None), ('FunctionDef', 'failures', None), ('FunctionDef', 'warnings', None), ('FunctionDef', 'floats', None)]


def docstrings(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, (ast.Module, ast.ClassDef,
                          ast.FunctionDef, ast.AsyncFunctionDef)):
            d = ast.get_docstring(n)
            out.append((type(n).__name__,
                        getattr(n, "name", "<module>"),
                        len(d) if d else None))
    return out


def errors(script, doc):
    errs = []
    if docstrings(script) != DOCSTRINGS:
        errs.append(f"docstrings drifted: {docstrings(script)}")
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
        self.assertTrue(errors(self.s + "\ndef _q():\n    'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
