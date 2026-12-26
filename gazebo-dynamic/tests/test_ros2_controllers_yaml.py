"""Controller YAML joint-name drift test (Issue #219). Stdlib only.

Canonical joints are motor0..2 (both URDFs). All three controller
YAMLs must declare only joints that exist in the URDF joint set, use
documented controller types, and keep their documented update_rate
stage (100/200/1000 Hz -- explicitly not unified). PID gains in
ros2_controllers.yaml stay kp8/kd0.55/ki1.2/i_clamp0.03.
"""
import os
import re
import unittest
import xml.etree.ElementTree as ET

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
CANONICAL = ["motor0", "motor1", "motor2"]
FILES = {
    "ros2/delta_description/config/controllers.yaml": {
        "update_rate": 100,
        "types": {"joint_state_broadcaster/JointStateBroadcaster",
                  "joint_trajectory_controller/JointTrajectoryController"}},
    "gazebo-dynamic/ros2/config/controllers.yaml": {
        "update_rate": 200,
        "types": {"joint_state_broadcaster/JointStateBroadcaster",
                  "joint_trajectory_controller/JointTrajectoryController"}},
    "gazebo-dynamic/ros2/config/ros2_controllers.yaml": {
        "update_rate": 1000,
        "types": {"joint_state_broadcaster/JointStateBroadcaster",
                  "effort_controllers/JointGroupEffortController"}},
}


def urdf_joints():
    path = os.path.join(
        ROOT, "gazebo-dynamic", "ros2", "urdf", "delta_robot.urdf")
    root = ET.parse(path).getroot()
    return {j.get("name") for j in root.iter("joint")}


def parse_controller_yaml(text):
    joints_m = re.search(r"joints:\s*\[([^\]]+)\]", text)
    rate_m = re.search(r"update_rate:\s*([\d.]+)", text)
    if not joints_m or not rate_m:
        raise ValueError("controller yaml missing joints/update_rate")
    return {
        "joints": [j.strip() for j in joints_m.group(1).split(",")],
        "update_rate": float(rate_m.group(1)),
        "types": set(re.findall(r"type:\s*(\S+)", text)),
    }


class TestRos2ControllersYaml(unittest.TestCase):
    def test_all_three_files(self):
        joints = urdf_joints()
        for rel, expected in FILES.items():
            with self.subTest(file=rel):
                with open(os.path.join(ROOT, rel)) as f:
                    parsed = parse_controller_yaml(f.read())
                self.assertEqual(parsed["joints"], CANONICAL)
                self.assertTrue(set(parsed["joints"]) <= joints,
                                f"{rel} joints not in URDF set")
                self.assertEqual(parsed["update_rate"],
                                 expected["update_rate"])
                self.assertEqual(parsed["types"], expected["types"])

    def test_pid_gains_unchanged(self):
        path = os.path.join(
            ROOT, "gazebo-dynamic", "ros2", "config",
            "ros2_controllers.yaml")
        with open(path) as f:
            text = f.read()
        for joint in CANONICAL:
            self.assertIn(
                f"{joint}: {{p: 8.0, i: 1.2, d: 0.55, i_clamp: 0.03}}",
                text)

    def test_motor_underscore_drift_rejected(self):
        parsed = parse_controller_yaml(
            "update_rate: 200\njoints: [motor_0, motor_1, motor_2]\n")
        self.assertNotEqual(parsed["joints"], CANONICAL)
        self.assertFalse(set(parsed["joints"]) <= urdf_joints())


if __name__ == "__main__":
    unittest.main()
