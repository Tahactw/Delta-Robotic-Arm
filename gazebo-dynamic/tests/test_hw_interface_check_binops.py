"""hw_interface_check.py binops vs HARDWARE_INTERFACE.md anchors parity (#1992)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BINOPS = [('Sub', 'REQUIRED_SIGNALS', 'names'), ('Div', 'Path(__file__).resolve().parent.parent', "'hardware_interface.json'"), ('Add', "['rod_twist_max_deg', 'cube_lat_mm', 'engaged', 'suction_force_n']", "[f'spin{i}' for i in range(6)]"), ('Div', 'Path(__file__).resolve().parent.parent', "'hardware_interface.json'"), ('Div', 'Path(__file__).resolve().parent.parent', "'hardware_interface.json'")]


def binops(script):
    return [(type(n.op).__name__, ast.unparse(n.left), ast.unparse(n.right))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.BinOp)]


def errors(script, doc):
    errs = []
    if binops(script) != BINOPS:
        errs.append(f"binops drifted: {binops(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q + r\n", self.d))


if __name__ == "__main__":
    unittest.main()
