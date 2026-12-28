"""config_check.py top-level classes vs CONTROL.md anchors parity (#1534)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
CLASSES = [('Report', []), ('ParseError', ['Exception'])]


def classes(script):
    return [(n.name, [ast.unparse(b) for b in n.bases])
            for n in ast.parse(script).body
            if isinstance(n, ast.ClassDef)]


def errors(script, doc):
    errs = []
    if classes(script) != CLASSES:
        errs.append(f"top-level classes drifted: {classes(script)}")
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
        self.assertTrue(errors(self.s + "\nclass Extra:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
