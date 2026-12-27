"""ESTOP.md topics vs hardware_interface.json signals (#1125).

Divergence pinned: /delta/estop is documented in ESTOP.md but absent
from hw signals entirely.
"""
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def errors(estop, hw):
    errs = []
    names = {s["name"] for s in hw["signals"]}
    if "/delta/estop" not in estop:
        errs.append("ESTOP.md pin missing: /delta/estop")
    if "/delta/estop" in names:
        errs.append("hw gained estop signal; update divergence pin deliberately")
    if len(names) != 7:
        errs.append(f"hw signal count drifted: {len(names)}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.e = (GD / "ESTOP.md").read_text()
        self.hw = json.loads((GD / "hardware_interface.json").read_text())

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.e, self.hw), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.e.replace("/delta/estop", "/delta/stop"), self.hw))


if __name__ == "__main__":
    unittest.main()
