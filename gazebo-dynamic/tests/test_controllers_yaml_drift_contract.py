"""Static contract: controllers.yaml cross-tree drift (#565). Text only."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SHARED = ROOT / "ros2" / "delta_description" / "config" / "controllers.yaml"
PREP = ROOT / "gazebo-dynamic" / "ros2" / "config" / "controllers.yaml"
COMMON = ["joint_state_broadcaster:",
          "type: joint_state_broadcaster/JointStateBroadcaster",
          "type: joint_trajectory_controller/JointTrajectoryController",
          "joints: [motor0, motor1, motor2]",
          "command_interfaces: [position]",
          "state_interfaces: [position, velocity]",
          "action_monitor_rate: 20.0",
          "allow_partial_joints_goal: false",
          "goal_time: 0.5"]


def check(shared, prep):
    errors = []
    for anchor in COMMON:
        if anchor not in shared or anchor not in prep:
            errors.append(f"common anchor {anchor!r} missing on one side")
    # Documented differences, pinned exactly (drift report, not identity):
    for anchor in ["update_rate: 100", "delta_controller:",
                   "state_publish_rate: 50.0",
                   "stopped_velocity_tolerance: 0.05",
                   "motor0: {trajectory: 0.05, goal: 0.02}"]:
        if anchor not in shared:
            errors.append(f"shared anchor {anchor!r} missing")
    for anchor in ["update_rate: 200", "delta_trajectory_controller:",
                   "state_publish_rate: 100.0",
                   "stopped_velocity_tolerance: 0.01"]:
        if anchor not in prep:
            errors.append(f"prep anchor {anchor!r} missing")
    if "delta_trajectory_controller" in shared:
        errors.append("shared file gained prep controller name")
    return errors


class TestControllersYamlDriftContract(unittest.TestCase):
    def setUp(self):
        self.shared = SHARED.read_text()
        self.prep = PREP.read_text()

    def test_contract(self):
        self.assertEqual(check(self.shared, self.prep), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.shared.replace("update_rate: 100",
                                                  "update_rate: 200"), self.prep))
        self.assertTrue(check(self.shared,
                              self.prep.replace("[motor0, motor1, motor2]",
                                                "[motor0, motor1]")))


if __name__ == "__main__":
    unittest.main()
