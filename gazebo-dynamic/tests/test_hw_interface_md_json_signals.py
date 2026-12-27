"""HARDWARE_INTERFACE.md signals vs hardware_interface.json (#1052).

Divergence pinned: the MD names the 4 topic signals; the 3 feedback/
torque signals exist only in the JSON.
"""
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SIGNALS = ["/delta/joint_cmd", "/delta/suction", "/delta/phase",
           "/model/conveyor/link/belt/track_cmd_vel",
           "joint_position_feedback", "joint_velocity_feedback",
           "joint_torque_cmd"]
JSON_ONLY = SIGNALS[4:]


def errors(md, hw):
    errs = []
    names = [s["name"] for s in hw["signals"]]
    if names != SIGNALS:
        errs.append(f"json signals drifted: {names}")
    for name in SIGNALS[:4]:
        if name not in md:
            errs.append(f"HARDWARE_INTERFACE.md missing signal {name}")
    for name in JSON_ONLY:
        if name in md:
            errs.append(f"MD now names {name}; update divergence pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.md = (GD / "HARDWARE_INTERFACE.md").read_text()
        self.hw = json.loads((GD / "hardware_interface.json").read_text())

    def test_pinned(self):
        self.assertEqual(errors(self.md, self.hw), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.md.replace("/delta/suction", "/delta/grip"), self.hw))


if __name__ == "__main__":
    unittest.main()
