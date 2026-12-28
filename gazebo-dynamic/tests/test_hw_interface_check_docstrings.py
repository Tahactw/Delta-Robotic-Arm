"""hw_interface_check.py docstrings vs HARDWARE_INTERFACE.md anchors parity (#2894)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DOCSTRINGS = [('Module', '<module>', 443), ('FunctionDef', 'check', None), ('FunctionDef', 'self_test', None), ('FunctionDef', 'main', None), ('FunctionDef', 'walk', None)]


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
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\ndef _q():\n    'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
