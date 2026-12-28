"""hw_interface_check.py annotated assignments vs HARDWARE_INTERFACE.md anchors parity (#2414)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ANNASSIGNS = []


def annassigns(script):
    return [(ast.unparse(n.target), ast.unparse(n.annotation))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.AnnAssign)]


def errors(script, doc):
    errs = []
    if annassigns(script) != ANNASSIGNS:
        errs.append(f"annassigns drifted: {annassigns(script)}")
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
        self.assertTrue(errors(self.s + "\nq: int = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
