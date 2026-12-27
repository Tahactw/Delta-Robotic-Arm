"""Exact static contract for ros2_controllers.yaml (#675).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ros2" / "config" / "ros2_controllers.yaml"


class TestGazeboRos2ControllersYamlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 850)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "ed27d15c775e749eb9a0dce45c90db45f6d4f060305cf8a97635f0dda51c3f5c")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 21)
        self.assertEqual(
            self.lines[0],
            "# ros2_control controllers for Delta (ROS2-prep r1, #80).")
        top = [ln for ln in self.lines
               if ln in ("controller_manager:", "delta_effort_controller:")]
        self.assertEqual(top, ["controller_manager:",
                               "delta_effort_controller:"])
        stripped = [ln.strip() for ln in self.lines]
        self.assertTrue(any(s.startswith("update_rate: 1000")
                            for s in stripped))
        types = [s for s in stripped if s.startswith("type: ")]
        self.assertEqual(types, [
            "type: joint_state_broadcaster/JointStateBroadcaster",
            "type: effort_controllers/JointGroupEffortController"])
        for token in ("joints: [motor0, motor1, motor2]",
                      "command_interfaces: [effort]",
                      "state_interfaces: [position, velocity, effort]"):
            self.assertIn(token, stripped)
        gains = [s for s in stripped if s.startswith("motor")]
        self.assertEqual(gains, [
            f"motor{i}: {{p: 8.0, i: 1.2, d: 0.55, i_clamp: 0.03}}"
            for i in range(3)])
        self.assertEqual(
            self.lines[-1],
            "      motor2: {p: 8.0, i: 1.2, d: 0.55, i_clamp: 0.03}")


if __name__ == "__main__":
    unittest.main()
