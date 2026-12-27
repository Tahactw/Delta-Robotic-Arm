"""Static contract: octave-pid-b inventory/metrics labelling (#762)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INV = ROOT / "octave-pid-b" / "01-data-inventory-A15.md"
MET = ROOT / "octave-pid-b" / "04-metrics-A19.md"


def check(inv, met):
    errors = []
    for name, text, anchors in [
        ("inventory", inv, ["# Octave PID-B — project-data inventory",
                            "Issue: #185", "Existing project data only",
                            "No new Gazebo/simulation run",
                            "no invented numbers", "not-measured"]),
        ("metrics", met, ["# PD/PID metrics table — Agent 19",
                          "Issue #188", "Existing Delta project data only",
                          "No new Gazebo simulation (HOLD)",
                          "explicit `not-measured`"]),
    ]:
        for anchor in anchors:
            if anchor not in text:
                errors.append(f"{name} anchor {anchor!r} missing")
        if text.count("not-measured") < 3:
            errors.append(f"{name} not-measured count low")
    return errors


class TestOctavePidBLabellingContract(unittest.TestCase):
    def setUp(self):
        self.inv = INV.read_text()
        self.met = MET.read_text()

    def test_contract(self):
        self.assertEqual(check(self.inv, self.met), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.inv.replace("not-measured", "measured"),
                              self.met))
        self.assertTrue(check(self.inv,
                              self.met.replace("No new Gazebo simulation (HOLD)",
                                               "New Gazebo simulation")))


if __name__ == "__main__":
    unittest.main()
