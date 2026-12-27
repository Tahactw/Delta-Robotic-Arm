"""BELT.md topics vs hardware_interface.json signals (#1124).

Divergence pinned: hw signals carry the gz belt topic only;
BELT.md's ROS2 /delta/belt_cmd_vel is absent from hw signals.
"""
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def errors(belt, hw):
    errs = []
    names = {s["name"] for s in hw["signals"]}
    for pin in ("/delta/belt_cmd_vel", "/model/conveyor/link/belt/track_cmd_vel"):
        if pin not in belt:
            errs.append(f"BELT.md pin missing: {pin}")
    if "/model/conveyor/link/belt/track_cmd_vel" not in names:
        errs.append("hw signals missing gz belt topic")
    if "/delta/belt_cmd_vel" in names:
        errs.append("hw gained ROS2 belt topic; update divergence pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.b = (GD / "BELT.md").read_text()
        self.hw = json.loads((GD / "hardware_interface.json").read_text())

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.b, self.hw), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.b.replace("track_cmd_vel", "track_vel"), self.hw))


if __name__ == "__main__":
    unittest.main()
