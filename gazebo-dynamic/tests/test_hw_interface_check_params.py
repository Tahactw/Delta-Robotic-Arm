"""hw_interface_check.py function parameters vs HARDWARE_INTERFACE.md anchors parity (#1347)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PARAMS = [('check', ['contract']), ('self_test', []), ('main', ['argv']), ('walk', ['v', 'path'])]


def params(script):
    return [(n.name, [a.arg for a in n.args.args])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if params(script) != PARAMS:
        errs.append(f"function parameters drifted: {params(script)}")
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
        self.assertTrue(errors(self.s.replace("def main(argv", "def main(args"), self.d))


if __name__ == "__main__":
    unittest.main()
