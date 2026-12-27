"""ESTOP.md vs ros_gz_bridge.yaml estop entry parity (#981).

Exact divergence pinned: ESTOP.md documents /delta/estop
(std_msgs/Bool <-> gz.msgs.Boolean, delta_bridge forwards it), but
ros_gz_bridge.yaml has no estop entry (joint_cmd/clock/camera only).
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
YAML_TOPICS = {"/delta/joint_cmd", "/clock", "/delta/camera/image"}


def yaml_ros_topics(text):
    return set(re.findall(r'ros_topic_name:\s*"([^"]+)"', text))


def errors(estop, yaml_text):
    errs = []
    for pin in ("/delta/estop", "std_msgs/Bool", "gz.msgs.Boolean",
                "torque", "forced to 0"):
        if pin not in estop:
            errs.append(f"ESTOP.md pin missing: {pin}")
    topics = yaml_ros_topics(yaml_text)
    if topics != YAML_TOPICS:
        errs.append(f"ros_gz_bridge.yaml topics drifted: {sorted(topics)}")
    if "/delta/estop" in topics:
        errs.append("yaml gained an estop entry; update divergence pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.e = (GD / "ESTOP.md").read_text()
        self.y = (GD / "ros2/config/ros_gz_bridge.yaml").read_text()

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.e, self.y), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.e.replace("std_msgs/Bool", "std_msgs/String"), self.y))
        self.assertTrue(errors(self.e, self.y + '- ros_topic_name: "/delta/estop"\n'))


if __name__ == "__main__":
    unittest.main()
