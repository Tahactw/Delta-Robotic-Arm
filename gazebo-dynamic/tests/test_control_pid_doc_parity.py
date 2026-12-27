"""CONTROL.md vs PID.md gains/cap/clamp parity (#864). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def anchors(text):
    def grab(pat):
        m = re.search(pat, text)
        return float(m.group(1)) if m else None
    return {
        "kp": grab(r"kp=([0-9.]+)"),
        "kd": grab(r"kd=([0-9.]+)"),
        "ki": grab(r"ki=([0-9.]+)"),
        "cap": grab(r"cap ([0-9.]+) N"),
        "clamp": grab(r"integral clamp (?:\+/-|±)([0-9.]+)"),
    }


EXPECTED = {"kp": 8.0, "kd": 0.55, "ki": 1.2, "cap": 1.40, "clamp": 0.03}


def errors(control, pid):
    errs = []
    for name, text in (("CONTROL.md", control), ("PID.md", pid)):
        got = anchors(text)
        if got != EXPECTED:
            errs.append(f"{name}: anchors {got} != {EXPECTED}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.c = (GD / "CONTROL.md").read_text()
        self.p = (GD / "PID.md").read_text()

    def test_parity(self):
        self.assertEqual(errors(self.c, self.p), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.c.replace("ki=1.2", "ki=1.3"), self.p))
        self.assertTrue(errors(self.c, self.p.replace("cap 1.40", "cap 1.50")))


if __name__ == "__main__":
    unittest.main()
