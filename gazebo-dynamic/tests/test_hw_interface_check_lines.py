"""hw_interface_check.py physical lines vs HARDWARE_INTERFACE.md anchors parity (#3044)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LINE_LENGTHS = [22, 62, 0, 72, 71, 73, 64, 75, 22, 3, 22, 24, 0, 34, 64, 73, 66, 0, 20, 15, 64, 38, 15, 60, 39, 38, 35, 73, 33, 50, 92, 71, 61, 85, 39, 82, 62, 53, 75, 42, 76, 75, 91, 25, 57, 50, 33, 57, 33, 61, 18, 51, 34, 72, 17, 0, 16, 105, 98, 39, 49, 24, 43, 27, 12, 0, 20, 53, 29, 26, 104, 25, 59, 48, 20, 25, 99, 36, 33, 0, 26, 20]


def line_lengths(script):
    return [len(x) for x in script.splitlines()]


def errors(script, doc):
    errs = []
    if line_lengths(script) != LINE_LENGTHS:
        errs.append(f"line lengths drifted: {line_lengths(script)}")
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
        self.assertTrue(errors(self.s + "x\n", self.d))


if __name__ == "__main__":
    unittest.main()
