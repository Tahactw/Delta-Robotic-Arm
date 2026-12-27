"""gz deps / ros_gz yaml gaps fix (delta-ros-ready-A r3)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def errors(pkg, yaml_text):
    errs = []
    for dep in ["ros_gz_bridge", "geometry_msgs", "sensor_msgs",
                "rosgraph_msgs", "rclpy", "std_msgs", "trajectory_msgs"]:
        if f">{dep}<" not in pkg:
            errs.append(f"package.xml missing depend {dep}")
    # belt/estop stay out of ros_gz yaml: delta_bridge forwards them in
    # code; adding yaml entries would double-forward. Gap documented.
    for topic in ["/delta/belt_cmd_vel", "/delta/estop"]:
        if topic in yaml_text:
            errs.append(f"{topic} in yaml would double-forward via delta_bridge")
    for topic in ["/delta/joint_cmd", "/clock", "/delta/camera/image"]:
        if topic not in yaml_text:
            errs.append(f"yaml lost {topic}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.p = (ROOT / "ros2/delta_bridge/package.xml").read_text()
        self.y = (GD / "ros2/config/ros_gz_bridge.yaml").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.p, self.y), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.p.replace("ros_gz_bridge", "x"), self.y))


if __name__ == "__main__":
    unittest.main()
