"""config_check.py physical lines vs CONTROL.md anchors parity (#3045)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LINE_LENGTHS = [22, 75, 0, 78, 71, 59, 0, 66, 35, 65, 67, 69, 0, 66, 66, 36, 3, 0, 34, 0, 15, 11, 11, 9, 10, 34, 40, 24, 0, 10, 0, 0, 10, 13, 62, 0, 63, 79, 0, 13, 30, 67, 0, 13, 30, 67, 0, 0, 28, 66, 0, 0, 33, 8, 47, 26, 63, 0, 0, 84, 43, 21, 51, 16, 0, 0, 49, 91, 97, 21, 0, 0, 49, 69, 68, 71, 20, 19, 68, 17, 32, 17, 18, 5, 29, 86, 5, 19, 90, 5, 20, 96, 5, 12, 37, 72, 28, 29, 5, 0, 0, 50, 26, 78, 5, 29, 73, 5, 12, 39, 45, 72, 5, 0, 0, 48, 8, 34, 32, 77, 0, 40, 32, 35, 33, 61, 16, 48, 37, 92, 40, 82, 32, 21, 0, 51, 38, 59, 49, 50, 52, 56, 0, 32, 12, 36, 46, 37, 29, 5, 0, 0, 38, 28, 0, 0, 72, 21, 55, 58, 61, 71, 0, 64, 41, 44, 39, 0, 67, 100, 40, 79, 53, 9, 40, 79, 53, 0, 32, 22, 47, 87, 60, 47, 85, 9, 47, 86, 0, 62, 69, 36, 19, 69, 48, 40, 100, 9, 40, 86, 0, 73, 71, 37, 16, 41, 75, 90, 46, 41, 78, 9, 41, 73, 0, 78, 66, 68, 94, 35, 87, 45, 9, 35, 85, 89, 0, 69, 21, 41, 79, 56, 97, 9, 41, 76, 0, 17, 0, 0, 47, 73, 92, 86, 60, 60, 61, 59, 92, 88, 34, 0, 62, 62, 8, 49, 29, 21, 69, 13, 34, 16, 0, 73, 17, 26, 51, 40, 40, 36, 41, 9, 35, 77, 85, 51, 29, 0, 0, 26, 20]


def line_lengths(script):
    return [len(x) for x in script.splitlines()]


def errors(script, doc):
    errs = []
    if line_lengths(script) != LINE_LENGTHS:
        errs.append(f"line lengths drifted: {line_lengths(script)}")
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
        self.assertTrue(errors(self.s + "x\n", self.d))


if __name__ == "__main__":
    unittest.main()
