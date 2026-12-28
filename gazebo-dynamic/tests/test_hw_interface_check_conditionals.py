"""hw_interface_check.py conditional expressions vs HARDWARE_INTERFACE.md anchors parity (#2053)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
CONDITIONALS = [("(Path(__file__).resolve().parent.parent / 'hardware_interface.json').exists()", "json.loads((Path(__file__).resolve().parent.parent / 'hardware_interface.json').read_text())", 'None'), ('argv is not None', 'argv', 'sys.argv[1:]'), ('args', 'Path(args[0])', "Path(__file__).resolve().parent.parent / 'hardware_interface.json'"), ('not errors', '0', '1'), ('not errors', "'PASS interface contract matches validated code values, placeholders explicit'", "'FAIL'")]


def conditionals(script):
    return [(ast.unparse(n.test), ast.unparse(n.body), ast.unparse(n.orelse))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.IfExp)]


def errors(script, doc):
    errs = []
    if conditionals(script) != CONDITIONALS:
        errs.append(f"conditionals drifted: {conditionals(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = 1 if q else 0\n", self.d))


if __name__ == "__main__":
    unittest.main()
