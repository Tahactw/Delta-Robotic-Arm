"""config_check.py binops vs CONTROL.md anchors parity (#1993)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BINOPS = [('BitOr', 'tuple[float, float]', 'None'), ('Div', 'belt_mm', '1000.0'), ('Div', 'root', "'run.sh'"), ('Div', 'root', "'README.md'"), ('Div', 'root', "'RUNBOOK.md'"), ('Div', "root / 'worlds'", "'pickplace.sdf'"), ('BitOr', 'list[str]', 'None'), ('Sub', 'a', 'b'), ('Div', 'root', "'worlds'"), ('Sub', 'bounds[0]', 'TOL'), ('Add', 'bounds[1]', 'TOL'), ('BitOr', 'Path', 'None')]


def binops(script):
    return [(type(n.op).__name__, ast.unparse(n.left), ast.unparse(n.right))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.BinOp)]


def errors(script, doc):
    errs = []
    if binops(script) != BINOPS:
        errs.append(f"binops drifted: {binops(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q + r\n", self.d))


if __name__ == "__main__":
    unittest.main()
