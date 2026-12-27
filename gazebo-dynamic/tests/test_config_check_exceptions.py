"""config_check.py raised exceptions vs CONTROL.md anchors parity (#1381)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RAISES = ['ParseError', 'ParseError', 'ParseError', 'ParseError', 'ParseError', 'ParseError']


def raises(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Raise):
            e = n.exc
            out.append(e.func.id if isinstance(e, ast.Call)
                       and isinstance(e.func, ast.Name)
                       else type(e).__name__ if e else "bare")
    return out


def errors(script, doc):
    errs = []
    if raises(script) != RAISES:
        errs.append(f"raised exceptions drifted: {raises(script)}")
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
        self.assertTrue(errors(self.s + "\nraise RuntimeError('x')\n", self.d))


if __name__ == "__main__":
    unittest.main()
