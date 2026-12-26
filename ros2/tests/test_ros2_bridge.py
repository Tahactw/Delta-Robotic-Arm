"""Stdlib tests for ros2/ bridge conversions + URDF (#85).

Run: python3 -m unittest discover -s ros2/tests
No rclpy/gz/xacro needed: conversions are pure, URDF is parsed as XML
and its constants checked against gazebo-dynamic/scripts/kinematics.py.
"""
import math
import os
import sys
import unittest
import xml.etree.ElementTree as ET

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(ROOT, "ros2", "delta_bridge"))
sys.path.insert(0, os.path.join(ROOT, "gazebo-dynamic", "scripts"))
from delta_bridge import conversions as cv  # noqa: E402


class TestJointCmd(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(cv.validate_joint_cmd([0.24, 0, -0.9]),
                         (0.24, 0.0, -0.9))
        self.assertEqual(cv.validate_joint_cmd((1.9, 1.0, 0.5)),
                         (1.9, 1.0, 0.5))

    def test_rejects_bad_shape_and_types(self):
        for bad in ([0.1, 0.2], [0.1] * 4, "0.1,0.2,0.3", None,
                    [True, 0.0, 0.0], ["0.1", 0.0, 0.0]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    cv.validate_joint_cmd(bad)

    def test_rejects_nonfinite_and_out_of_limit(self):
        for bad in ([float("nan"), 0, 0], [0, float("inf"), 0],
                    [0, 0, -0.91], [1.91, 0, 0]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    cv.validate_joint_cmd(bad)


class TestTrajectory(unittest.TestCase):
    def test_any_order_maps_by_name(self):
        self.assertEqual(
            cv.trajectory_point_cmd(["motor2", "motor0", "motor1"],
                                    [0.3, 0.1, 0.2]),
            (0.1, 0.2, 0.3))

    def test_partial_duplicate_unknown_rejected(self):
        for names in (["motor0", "motor1"], ["motor0"] * 3,
                      ["motor0", "motor1", "motor9"]):
            with self.subTest(names=names):
                with self.assertRaises(ValueError):
                    cv.trajectory_point_cmd(names, [0.1, 0.2, 0.3])


class TestTrajectorySchedule(unittest.TestCase):
    NAMES = ["motor2", "motor0", "motor1"]

    def test_ordered_multi_point_delays_and_mapping(self):
        sched = cv.trajectory_schedule(self.NAMES, [
            ([0.2, 0.0, 0.1], 0.0),
            ([0.3, 0.1, 0.2], 0.5),
            ([0.4, 0.2, 0.3], 1.25),
        ])
        self.assertEqual([d for d, _ in sched], [0.0, 0.5, 0.75])
        self.assertEqual([q for _, q in sched],
                         [(0.0, 0.1, 0.2), (0.1, 0.2, 0.3),
                          (0.2, 0.3, 0.4)])

    def test_first_point_delay_is_time_from_start(self):
        sched = cv.trajectory_schedule(
            ["motor0", "motor1", "motor2"], [([0, 0, 0], 2.0)])
        self.assertEqual(sched, [(2.0, (0.0, 0.0, 0.0))])

    def test_timing_rejected_whole(self):
        names = ["motor0", "motor1", "motor2"]
        for bad in ([], [([0, 0, 0], -0.1)],
                    [([0, 0, 0], float("nan"))],
                    [([0, 0, 0], True)],
                    [([0, 0, 0], 0.5), ([0, 0, 0], 0.5)],
                    [([0, 0, 0], 1.0), ([0, 0, 0], 0.5)]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    cv.trajectory_schedule(names, bad)

    def test_bad_later_point_rejects_whole(self):
        names = ["motor0", "motor1", "motor2"]
        with self.assertRaises(ValueError):
            cv.trajectory_schedule(names, [([0, 0, 0], 0.0),
                                           ([9.9, 0, 0], 1.0)])


class TestLabel(unittest.TestCase):
    def test_valid_and_empty_release(self):
        self.assertEqual(cv.sanitize_label("cube_0_red"), "cube_0_red")
        self.assertEqual(cv.sanitize_label(""), "")

    def test_rejects_csv_control_and_long(self):
        for bad in ("a,b", "a\nb", "a\x00b", "x" * 65, 3):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    cv.sanitize_label(bad)
        with self.assertRaises(ValueError):
            cv.sanitize_label("", allow_empty=False)


class TestUrdf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = os.path.join(ROOT, "ros2", "delta_description", "urdf",
                            "delta.urdf.xacro")
        with open(path) as f:
            cls.text = f.read()
        cls.root = ET.fromstring(cls.text)

    def test_constants_match_kinematics(self):
        import kinematics as kin
        props = {e.get("name"): float(e.get("value"))
                 for e in self.root.iter()
                 if e.tag.endswith("}property")}
        for name, val in [("Rb", kin.Rb), ("Rp", kin.Rp),
                          ("L1", kin.L1), ("L2", kin.L2),
                          ("ZB", kin.ZB)]:
            self.assertAlmostEqual(props[name], val, places=9)

    def test_motor_joints_limits_and_control_interface(self):
        joints = {e.get("name"): e for e in self.root.iter("joint")}
        # motor0..2 are generated by the xacro arm macro
        self.assertIn("motor${i}", joints)
        limit = joints["motor${i}"].find("limit")
        self.assertEqual(float(limit.get("lower")), cv.Q_MIN)
        self.assertEqual(float(limit.get("upper")), cv.Q_MAX)
        self.assertEqual(float(limit.get("effort")), cv.TORQUE_CAP_NM)
        rc = self.root.find("ros2_control")
        self.assertEqual([j.get("name") for j in rc.findall("joint")],
                         list(cv.JOINT_NAMES))

    def test_sim_real_plugin_swap_present(self):
        self.assertIn("gz_ros2_control/GazeboSimSystem", self.text)
        self.assertIn("$(arg hardware_plugin)", self.text)
        self.assertIn('name="sim"', self.text)

    def test_controllers_yaml_matches_joints(self):
        path = os.path.join(ROOT, "ros2", "delta_description", "config",
                            "controllers.yaml")
        with open(path) as f:
            text = f.read()
        self.assertIn("joints: [motor0, motor1, motor2]", text)
        self.assertIn("joint_trajectory_controller", text)


if __name__ == "__main__":
    unittest.main()
