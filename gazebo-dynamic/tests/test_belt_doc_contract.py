"""Static contract for gazebo-dynamic/BELT.md (#396).

Read-only: BELT.md is read as text only. No Gazebo/simulation.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BELT = ROOT / "gazebo-dynamic" / "BELT.md"
LITERALS = [
    "ROS2 `/delta/belt_cmd_vel` (`std_msgs/Float64`, m/s, validated [-1, 1]",
    "matching TrackController min/max_velocity in gen_world.py",
    "delta_bridge -> gz `/model/conveyor/link/belt/track_cmd_vel`",
    "(`gz.msgs.Double`) -> gz-sim TrackController on conveyor/belt link.",
    "Invalid (non-finite, bool, out of range) commands dropped with warning.",
    "Default scenario belt speed remains 0.10 m/s (gen_world.py)",
    "only forwards explicit commands.",
    "Dynamics evidence (compile+seed7/42)",
    "is the Dash gate before merge.",
]
# The gate must not be upgraded to already-measured.
FORBIDDEN = ["already measured", "evidence measured", "gate passed",
             "seed7/42 verified", "dynamics verified"]


def errors(text):
    errs = [f"literal missing: {lit}" for lit in LITERALS if lit not in text]
    errs += [f"gate upgraded: {lit}" for lit in FORBIDDEN
             if lit in text.lower()]
    return errs


class BeltDocContract(unittest.TestCase):
    def setUp(self):
        self.text = BELT.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace("[-1, 1]", "[-2, 2]")))
        self.assertTrue(errors(self.text.replace("0.10 m/s", "0.20 m/s")))
        self.assertTrue(errors(self.text.replace(
            "is the Dash gate before merge.", "already measured.")))
        self.assertTrue(errors(self.text.replace(
            "/delta/belt_cmd_vel", "/delta/belt_cmd")))


if __name__ == "__main__":
    unittest.main()
