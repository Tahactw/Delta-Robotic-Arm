"""hw_interface_check.py lambda params vs HARDWARE_INTERFACE.md anchors parity (#1750)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LAMBDAS = []


def lambdas(script):
    return [[a.arg for a in n.args.args]
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Lambda)]


def errors(script, doc):
    errs = []
    if lambdas(script) != LAMBDAS:
        errs.append(f"lambda params drifted: {lambdas(script)}")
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
        self.assertTrue(errors(self.s + "\n_f = lambda q: q\n", self.d))


if __name__ == "__main__":
    unittest.main()
