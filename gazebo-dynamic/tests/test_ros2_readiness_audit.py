"""ROS2 readiness audit blockers/commands labelled (delta-ros-ready-A r1)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def errors(audit, yaml_text):
    errs = []
    for anchor in ["DeltaHardwareInterface", "mock_components",
                   "/delta/belt_cmd_vel", "/delta/estop",
                   "seed 7+42", "Jazzy", "Harmonic",
                   "[offline, anyone]", "[Jazzy+Harmonic host, Dash gate]",
                   "colcon build --packages-select delta_bridge",
                   "ros2 run delta_bridge bridge_node",
                   "ros2_verify.py --self-test"]:
        if anchor not in audit:
            errs.append(f"audit missing {anchor}")
    for topic in ["/delta/joint_cmd", "/clock", "/delta/camera/image"]:
        if topic not in yaml_text:
            errs.append(f"bridge yaml lost {topic}; update audit")
    for topic in ["/delta/belt_cmd_vel", "/delta/estop"]:
        if topic in yaml_text:
            errs.append(f"bridge yaml gained {topic}; update audit blocker 3")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.a = (GD / "ROS2_READINESS_AUDIT.md").read_text()
        self.y = (GD / "ros2/config/ros_gz_bridge.yaml").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.a, self.y), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.a, self.y + '\n- ros_topic_name: "/delta/estop"\n'))


if __name__ == "__main__":
    unittest.main()
