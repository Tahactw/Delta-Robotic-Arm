"""hw_interface_check.py f-string roots vs HARDWARE_INTERFACE.md anchors parity (#1870)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ROOTS = ['sorted(missing)', 'path', 'key', 'limits.get(key)', 'want', 'key', "limits.get('pid', {}).get(key)", 'want', 'path', 'i', 'path', 'k', 'path', 'i']


def roots(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.JoinedStr):
            for v in n.values:
                if isinstance(v, ast.FormattedValue):
                    x = v.value
                    while isinstance(x, (ast.Attribute, ast.Subscript)):
                        x = x.value
                    out.append(x.id if isinstance(x, ast.Name) else ast.unparse(x))
    return out


def errors(script, doc):
    errs = []
    if roots(script) != ROOTS:
        errs.append(f"f-string roots drifted: {roots(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = f'{q}'\n", self.d))


if __name__ == "__main__":
    unittest.main()
