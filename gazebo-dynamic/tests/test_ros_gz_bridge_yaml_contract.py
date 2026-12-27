"""Static contract: ros2/config/ros_gz_bridge.yaml topics (#607).

Text parse only: no yaml library, no ROS import.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "ros2" / "config" / "ros_gz_bridge.yaml"
KEYS = ["ros_topic_name", "gz_topic_name", "ros_type_name",
        "gz_type_name", "direction"]
EXPECTED = [
    ("/delta/joint_cmd", "/delta/joint_cmd",
     "geometry_msgs/msg/Vector3", "gz.msgs.Vector3d", "ROS_TO_GZ"),
    ("/clock", "/clock",
     "rosgraph_msgs/msg/Clock", "gz.msgs.Clock", "GZ_TO_ROS"),
    ("/delta/camera/image", "/camera",
     "sensor_msgs/msg/Image", "gz.msgs.Image", "GZ_TO_ROS"),
]
ANCHORS = ["# ros_gz_bridge topics (ROS2-prep r1, #80)",
           "no topic renames in sim"]


def parse(text):
    entries, current = [], None
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("- "):
            current = {}
            entries.append(current)
            line = line[2:]
        if current is None or ":" not in line:
            return None
        key, _, value = line.partition(":")
        current[key.strip()] = value.strip().strip('"')
    return entries


def check(text):
    errors = []
    for anchor in ANCHORS:
        if anchor not in text:
            errors.append(f"anchor {anchor!r} missing")
    entries = parse(text)
    if entries is None:
        return errors + ["unparseable bridge entry"]
    for entry in entries:
        if list(entry) != KEYS:
            errors.append(f"entry keys {list(entry)}")
    got = [tuple(e.get(k) for k in KEYS) for e in entries]
    if got != EXPECTED:
        errors.append(f"bridge entries {got}")
    return errors


class TestRosGzBridgeYamlContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("ROS_TO_GZ", "GZ_TO_ROS")))
        self.assertTrue(check(self.text.replace('"/camera"',
                                                '"/delta/camera"')))


if __name__ == "__main__":
    unittest.main()
