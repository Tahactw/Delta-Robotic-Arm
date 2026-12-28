"""Exact static contract for ros2/delta_bridge/package.xml (#1738, A16)."""
import hashlib
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2/delta_bridge/package.xml"
SIZE = 1023
SHA256 = "29b47e1fc0a28506b1f218197fcab916337bc4254090a4817bc112d4332ee172"
LINES = ['<?xml version="1.0"?>', '<package format="3">', '  <name>delta_bridge</name>', '  <version>0.1.0</version>', '  <description>ROS2 to Gazebo transport bridge for the Delta robot (issue #85).</description>', '  <maintainer email="agent4@squad1">Agent 4, Squad 1</maintainer>', '  <license>Apache-2.0</license>', '  <buildtool_depend>ament_python</buildtool_depend>', '  <depend>rclpy</depend>', '  <depend>std_msgs</depend>', '  <depend>trajectory_msgs</depend>', '  <exec_depend>launch</exec_depend>', '  <exec_depend>launch_ros</exec_depend>', '  <!-- Gazebo Harmonic system libraries (gz.msgs10 / gz.transport13', '       Python bindings imported deferred in bridge_node.py); provided', '       by the Harmonic install, not by a ROS package. -->', '  <exec_depend>gz-msgs10</exec_depend>', '  <exec_depend>gz-transport13</exec_depend>', '  <exec_depend>ros_gz_bridge</exec_depend>', '  <exec_depend>geometry_msgs</exec_depend>', '  <exec_depend>sensor_msgs</exec_depend>', '  <exec_depend>rosgraph_msgs</exec_depend>', '  <export><build_type>ament_python</build_type></export>', '</package>']


class TestExact(unittest.TestCase):
    def test_exact(self):
        data = SRC.read_bytes()
        self.assertEqual(len(data), SIZE)
        self.assertEqual(hashlib.sha256(data).hexdigest(), SHA256)
        self.assertEqual(data.decode().splitlines(), LINES)
        root = ET.fromstring(data)
        self.assertEqual(root.tag, "package")
        self.assertEqual(root.attrib, {"format": "3"})
        self.assertEqual([c.tag for c in root],
                         ["name", "version", "description", "maintainer",
                          "license", "buildtool_depend", "depend", "depend", "depend", "exec_depend", "exec_depend",
                          "exec_depend", "exec_depend", "exec_depend",
                          "exec_depend", "exec_depend", "exec_depend", "export"])
        self.assertEqual([e.text for e in root.findall("depend")],
                         ["rclpy", "std_msgs", "trajectory_msgs"])
        self.assertEqual([e.text for e in root.findall("exec_depend")],
                         ["launch", "launch_ros", "gz-msgs10",
                          "gz-transport13", "ros_gz_bridge", "geometry_msgs",
                          "sensor_msgs", "rosgraph_msgs"])


if __name__ == "__main__":
    unittest.main()
