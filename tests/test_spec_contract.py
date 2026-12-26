"""Static contract-presence pins for SPEC.md (#335). Text checks only.

SPEC.md is a shared file and is not edited here; a failure means report the
conflict to Dash/Remy per SPEC's own rule.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PINS = [
    "/delta/joint_cmd", "Vector3d", "/delta/suction", "/delta/phase",
    "track_cmd_vel", "/main_cam", "/vision_cam", "/closeup_cam",
    "1.40 N·m", "Rb 74.65", "Rp 34.7", "L1 129.9", "L2 315.7",
    "**Delta Robot**", "never Delta X",
    "Seed 7 and seed 42", "6/6",
    "**Dash / Team A:**", "**Barry / Team B:**",
    "Merge Bot workflow is the only routine merge path",
    "Only one `domain:dynamics` PR may merge at a time",
    "`status:ready` at least 2x active workers",
    "15-minute lease",
    "Nobody merges their own work",
]


def errors(text):
    return [f"SPEC pin missing: {p}" for p in PINS if p not in text]


class SpecContract(unittest.TestCase):
    def setUp(self):
        self.text = (ROOT / "SPEC.md").read_text()

    def test_spec_pins_present(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace("1.40 N·m", "2.00 N·m")))
        self.assertTrue(errors(self.text.replace("L2 315.7", "L2 316.7")))
        self.assertTrue(errors(self.text.replace("/delta/suction", "/delta/gripper")))
        self.assertTrue(errors(self.text.replace(
            "Only one `domain:dynamics` PR may merge at a time", "Dynamics PRs merge freely")))


if __name__ == "__main__":
    unittest.main()
