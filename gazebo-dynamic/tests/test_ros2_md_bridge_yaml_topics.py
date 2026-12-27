"""ROS2.md topic names vs ros_gz_bridge.yaml topic set (#1013).

Exact divergence pinned: ROS2.md names no /delta/* topics at all (it is
a structure/limits doc), while the yaml bridges joint_cmd/clock/camera.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
YAML_ROS = {"/delta/joint_cmd", "/clock", "/delta/camera/image"}
YAML_GZ = {"/delta/joint_cmd", "/clock", "/camera"}


def errors(ros2_md, yaml_text):
    errs = []
    ros = set(re.findall(r'ros_topic_name:\s*"([^"]+)"', yaml_text))
    gz = set(re.findall(r'gz_topic_name:\s*"([^"]+)"', yaml_text))
    if ros != YAML_ROS:
        errs.append(f"yaml ros topics drifted: {sorted(ros)}")
    if gz != YAML_GZ:
        errs.append(f"yaml gz topics drifted: {sorted(gz)}")
    named = set(re.findall(r"/delta/[a-z_]+", ros2_md))
    if named:
        errs.append(f"ROS2.md now names topics {sorted(named)}; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.md = (GD / "ROS2.md").read_text()
        self.y = (GD / "ros2/config/ros_gz_bridge.yaml").read_text()

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.md, self.y), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.md, self.y.replace("/delta/joint_cmd", "/delta/joint", 1)))
        self.assertTrue(errors(self.md + "\n/delta/joint_cmd\n", self.y))


if __name__ == "__main__":
    unittest.main()
