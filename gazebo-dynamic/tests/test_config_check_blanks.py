"""config_check.py blank lines vs CONTROL.md anchors parity (#3165)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BLANK_LINES = [3, 7, 13, 18, 20, 29, 31, 32, 36, 39, 43, 47, 48, 51, 52, 58, 59, 65, 66, 71, 72, 100, 101, 114, 115, 121, 135, 143, 151, 152, 155, 156, 163, 168, 178, 189, 201, 215, 227, 237, 239, 240, 252, 263, 278, 279]


def blank_lines(script):
    return [i + 1 for i, x in enumerate(script.splitlines())
            if not x.strip()]


def errors(script, doc):
    errs = []
    if blank_lines(script) != BLANK_LINES:
        errs.append(f"blank lines drifted: {blank_lines(script)}")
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
        self.assertTrue(errors(self.s + "\n", self.d))


if __name__ == "__main__":
    unittest.main()
