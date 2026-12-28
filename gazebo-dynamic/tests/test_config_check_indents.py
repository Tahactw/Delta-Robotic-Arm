"""config_check.py indent levels vs CONTROL.md anchors parity (#3195)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
INDENTS = [0, 0, None, 0, 0, 0, None, 0, 0, 0, 0, 0, None, 0, 0, 0, 0, None, 0, None, 0, 0, 0, 0, 0, 0, 0, 0, None, 0, None, None, 0, 0, 1, None, 1, 2, None, 1, 1, 2, None, 1, 1, 2, None, None, 0, 1, None, None, 0, 1, 2, 1, 2, None, None, 0, 1, 1, 2, 1, None, None, 0, 1, 1, 1, None, None, 0, 1, 1, 1, 1, 2, 3, 3, 3, 3, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 2, 2, 2, 1, None, None, 0, 1, 2, 1, 1, 2, 1, 1, 2, 2, 2, 1, None, None, 0, 1, 2, 1, 2, None, 1, 2, 2, 3, 4, 3, 4, 3, 4, 3, 4, 3, 2, None, 1, 1, 2, 3, 3, 3, 4, None, 1, 1, 2, 2, 2, 2, 1, None, None, 0, 1, None, None, 0, 1, 1, 1, 1, 1, None, 1, 1, 1, 1, None, 1, 1, 2, 4, 4, 1, 2, 4, 4, None, 1, 1, 2, 4, 1, 2, 4, 1, 2, 4, None, 1, 1, 1, 1, 2, 1, 2, 4, 1, 2, 4, None, 1, 1, 1, 1, 2, 4, 4, 1, 2, 4, 1, 2, 4, None, 1, 1, 1, 1, 2, 4, 4, 1, 2, 4, 4, None, 1, 1, 2, 4, 1, 2, 1, 2, 4, None, 1, None, None, 0, 1, 1, 6, 1, 1, 1, 1, 1, 1, 1, None, 1, 4, 1, 2, 1, 2, 3, 2, 3, 2, None, 1, 1, 2, 3, 3, 3, 3, 2, 1, 2, 3, 2, 3, 1, None, None, 0, 1]


def indents(script):
    return [(len(x) - len(x.lstrip(" "))) // 4 if x.strip() else None
            for x in script.splitlines()]


def errors(script, doc):
    errs = []
    if indents(script) != INDENTS:
        errs.append(f"indents drifted: {indents(script)}")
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
        self.assertTrue(errors(self.s + "    x\n", self.d))


if __name__ == "__main__":
    unittest.main()
