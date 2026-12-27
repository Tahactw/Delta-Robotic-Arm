"""BELT.md vs ROS2_VERIFY.md belt topic/type/default parity (#865)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
GZ_TOPIC = "/model/conveyor/link/belt/track_cmd_vel"


def errors(belt, verify):
    errs = []
    for name, text in (("BELT.md", belt), ("ROS2_VERIFY.md", verify)):
        if GZ_TOPIC not in text:
            errs.append(f"{name}: gz belt topic missing")
        if "Double" not in text:
            errs.append(f"{name}: Double type missing")
        if "0.10" not in text:
            errs.append(f"{name}: documented default 0.10 missing")
    for pin in ("/delta/belt_cmd_vel", "std_msgs/Float64", "validated [-1, 1]"):
        if pin not in belt:
            errs.append(f"BELT.md: pin missing: {pin}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.b = (GD / "BELT.md").read_text()
        self.v = (GD / "ROS2_VERIFY.md").read_text()

    def test_parity(self):
        self.assertEqual(errors(self.b, self.v), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.b.replace("track_cmd_vel", "belt_vel"), self.v))
        self.assertTrue(errors(self.b, self.v.replace("0.10", "0.20")))


if __name__ == "__main__":
    unittest.main()
