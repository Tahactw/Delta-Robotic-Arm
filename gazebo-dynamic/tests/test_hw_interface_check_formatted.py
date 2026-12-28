"""hw_interface_check.py formatted values vs HARDWARE_INTERFACE.md anchors parity (#2834)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FORMATTED = [(-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None), (-1, None)]


def formatted(script):
    return [(n.conversion,
             ast.unparse(n.format_spec) if n.format_spec else None)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FormattedValue)]


def errors(script, doc):
    errs = []
    if formatted(script) != FORMATTED:
        errs.append(f"formatted drifted: {formatted(script)}")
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
        self.assertTrue(errors(self.s + "\nq = f'{1}'\n", self.d))


if __name__ == "__main__":
    unittest.main()
