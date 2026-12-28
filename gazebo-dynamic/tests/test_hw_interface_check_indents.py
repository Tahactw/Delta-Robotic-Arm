"""hw_interface_check.py indent levels vs HARDWARE_INTERFACE.md anchors parity (#3194)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
INDENTS = [0, 0, None, 0, 0, 0, 0, 0, 0, 0, 0, 0, None, 0, 0, 0, 5, None, 0, 1, 1, 1, 1, 2, 1, 1, 2, 3, 1, 2, 3, 1, 1, 2, 1, 1, 2, 1, 2, 1, 1, 3, 2, 1, 2, 3, 2, 3, 2, 3, 1, 1, 1, 2, 1, None, 0, 1, 2, 1, 1, 1, 2, 1, 1, None, 0, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 1, None, 0, 1]


def indents(script):
    return [(len(x) - len(x.lstrip(" "))) // 4 if x.strip() else None
            for x in script.splitlines()]


def errors(script, doc):
    errs = []
    if indents(script) != INDENTS:
        errs.append(f"indents drifted: {indents(script)}")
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
        self.assertTrue(errors(self.s + "    x\n", self.d))


if __name__ == "__main__":
    unittest.main()
