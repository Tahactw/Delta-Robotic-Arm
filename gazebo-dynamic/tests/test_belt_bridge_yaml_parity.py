"""BELT.md vs ros_gz_bridge.yaml belt entry parity (#980).

Exact divergence pinned: BELT.md documents the belt bridge topics/types,
but ros_gz_bridge.yaml has no belt entry at all (joint_cmd/clock/camera
only). Neither source is edited here.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
YAML_TOPICS = {"/delta/joint_cmd", "/clock", "/delta/camera/image"}


def yaml_ros_topics(text):
    return set(re.findall(r'ros_topic_name:\s*"([^"]+)"', text))


def errors(belt, yaml_text):
    errs = []
    for pin in ("/delta/belt_cmd_vel", "std_msgs/Float64",
                "/model/conveyor/link/belt/track_cmd_vel", "gz.msgs.Double",
                "validated [-1, 1]", "0.10 m/s"):
        if pin not in belt:
            errs.append(f"BELT.md pin missing: {pin}")
    topics = yaml_ros_topics(yaml_text)
    if topics != YAML_TOPICS:
        errs.append(f"ros_gz_bridge.yaml topics drifted: {sorted(topics)}")
    if any("belt" in t for t in topics) or "belt" in yaml_text.lower().split("topics")[-1]:
        errs.append("yaml gained a belt entry; update divergence pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.b = (GD / "BELT.md").read_text()
        self.y = (GD / "ros2/config/ros_gz_bridge.yaml").read_text()

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.b, self.y), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.b.replace("/delta/belt_cmd_vel", "/delta/belt_vel"), self.y))
        self.assertTrue(errors(self.b, self.y + '- ros_topic_name: "/delta/belt_cmd_vel"\n'))


if __name__ == "__main__":
    unittest.main()
