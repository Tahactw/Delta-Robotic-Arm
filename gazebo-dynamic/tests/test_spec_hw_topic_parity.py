"""SPEC.md topic contract vs hardware_interface.json topics (#1081)."""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SPEC_TOPICS = {"/closeup_cam", "/delta/joint_cmd", "/delta/phase",
               "/delta/suction", "/main_cam", "/vision_cam", "track_cmd_vel"}
SHARED = {"/delta/joint_cmd", "/delta/phase", "/delta/suction"}


def errors(spec, hw):
    errs = []
    topics = set(re.findall(r"/delta/[a-z_]+|/main_cam|/vision_cam|/closeup_cam|track_cmd_vel", spec))
    if topics != SPEC_TOPICS:
        errs.append(f"SPEC topics drifted: {sorted(topics)}")
    names = {s["name"] for s in hw["signals"]}
    if not SHARED <= names:
        errs.append("hardware signals missing shared SPEC topics")
    if "/model/conveyor/link/belt/track_cmd_vel" not in names:
        errs.append("hardware belt topic missing (SPEC names bare track_cmd_vel)")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.spec = (ROOT / "SPEC.md").read_text()
        self.hw = json.loads((GD / "hardware_interface.json").read_text())

    def test_pinned(self):
        self.assertEqual(errors(self.spec, self.hw), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.spec.replace("/delta/suction", "/delta/grip"), self.hw))


if __name__ == "__main__":
    unittest.main()
