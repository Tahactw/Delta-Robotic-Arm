"""Contract test for gazebo-dynamic/ros2/config/ros_gz_bridge.yaml (#215).

Stdlib only (no PyYAML): parses the flat list-of-mappings shape the
bridge config uses and asserts exact topic/type/direction contracts,
no duplicate ros_topic_name, and no malformed entries.
Run: python3 -m unittest discover -s ros2/tests
"""
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
YAML_PATH = os.path.join(
    ROOT, "gazebo-dynamic", "ros2", "config", "ros_gz_bridge.yaml")

EXPECTED = [
    {"ros_topic_name": "/delta/joint_cmd",
     "gz_topic_name": "/delta/joint_cmd",
     "ros_type_name": "geometry_msgs/msg/Vector3",
     "gz_type_name": "gz.msgs.Vector3d",
     "direction": "ROS_TO_GZ"},
    {"ros_topic_name": "/clock",
     "gz_topic_name": "/clock",
     "ros_type_name": "rosgraph_msgs/msg/Clock",
     "gz_type_name": "gz.msgs.Clock",
     "direction": "GZ_TO_ROS"},
    {"ros_topic_name": "/delta/camera/image",
     "gz_topic_name": "/camera",
     "ros_type_name": "sensor_msgs/msg/Image",
     "gz_type_name": "gz.msgs.Image",
     "direction": "GZ_TO_ROS"},
]
FIELDS = ("ros_topic_name", "gz_topic_name", "ros_type_name",
          "gz_type_name", "direction")


def parse_bridge_yaml(text):
    """Parse flat `- key: value` entries; raise ValueError if malformed."""
    entries, current = [], None
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].rstrip() if " #" in raw else raw.rstrip()
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        m = re.match(r"^-\s+(\w+):\s*(.+)$", line)
        if m:
            current = {}
            entries.append(current)
        else:
            m = re.match(r"^\s+(\w+):\s*(.+)$", line)
            if not m or current is None:
                raise ValueError(f"malformed bridge yaml line: {raw!r}")
        key, value = m.group(1), m.group(2).strip().strip('"').strip("'")
        if key in current:
            raise ValueError(f"duplicate field {key} in one entry")
        current[key] = value
    for entry in entries:
        missing = [f for f in FIELDS if not entry.get(f)]
        if missing:
            raise ValueError(f"bridge entry missing {missing}: {entry}")
        extra = [k for k in entry if k not in FIELDS]
        if extra:
            raise ValueError(f"bridge entry has unknown fields {extra}")
    names = [e["ros_topic_name"] for e in entries]
    if len(names) != len(set(names)):
        raise ValueError(f"duplicate ros_topic_name entries: {names}")
    return entries


class TestRosGzBridgeYaml(unittest.TestCase):
    def test_exact_contract_on_main(self):
        with open(YAML_PATH) as f:
            self.assertEqual(parse_bridge_yaml(f.read()), EXPECTED)

    def test_duplicate_ros_topic_fails(self):
        text = "\n".join(
            f'- ros_topic_name: "/clock"\n  gz_topic_name: "/clock"\n'
            f'  ros_type_name: "rosgraph_msgs/msg/Clock"\n'
            f'  gz_type_name: "gz.msgs.Clock"\n  direction: GZ_TO_ROS'
            for _ in range(2))
        with self.assertRaises(ValueError):
            parse_bridge_yaml(text)

    def test_missing_type_fails(self):
        text = ('- ros_topic_name: "/delta/joint_cmd"\n'
                '  gz_topic_name: "/delta/joint_cmd"\n'
                '  direction: ROS_TO_GZ\n')
        with self.assertRaises(ValueError):
            parse_bridge_yaml(text)

    def test_malformed_line_fails(self):
        with self.assertRaises(ValueError):
            parse_bridge_yaml("ros_topic_name /clock\n")


if __name__ == "__main__":
    unittest.main()
