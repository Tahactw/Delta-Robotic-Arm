"""Static exact-pin contract ros2/delta_bridge/package.xml (#661)."""
import hashlib, unittest, xml.etree.ElementTree as ET
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "delta_bridge" / "package.xml"
EXPECTED_SIZE = 1023
EXPECTED_SHA256 = "29b47e1fc0a28506b1f218197fcab916337bc4254090a4817bc112d4332ee172"
HEADINGS = ['<?xml version="1.0"?>', '<package format="3">', '  <name>delta_bridge</name>', '  <version>0.1.0</version>', '  <description>ROS2 to Gazebo transport bridge for the Delta robot (issue #85).</description>', '  <maintainer email="agent4@squad1">Agent 4, Squad 1</maintainer>', '  <license>Apache-2.0</license>', '  <buildtool_depend>ament_python</buildtool_depend>', '  <depend>rclpy</depend>', '  <depend>std_msgs</depend>', '  <depend>trajectory_msgs</depend>', '  <exec_depend>launch</exec_depend>', '  <exec_depend>launch_ros</exec_depend>', '  <!-- Gazebo Harmonic system libraries (gz.msgs10 / gz.transport13', '       Python bindings imported deferred in bridge_node.py); provided', '       by the Harmonic install, not by a ROS package. -->', '  <exec_depend>gz-msgs10</exec_depend>', '  <exec_depend>gz-transport13</exec_depend>', '  <exec_depend>ros_gz_bridge</exec_depend>', '  <exec_depend>geometry_msgs</exec_depend>', '  <exec_depend>sensor_msgs</exec_depend>', '  <exec_depend>rosgraph_msgs</exec_depend>', '  <export><build_type>ament_python</build_type></export>', '</package>']

ROOT_TAG = "package"
ROOT_ATTRS = {"format": "3"}
ELEMENTS = [('name', 'delta_bridge'), ('version', '0.1.0'), ('description', 'ROS2 to Gazebo transport bridge for the Delta robot (issue #85).'), ('maintainer', 'Agent 4, Squad 1'), ('license', 'Apache-2.0'), ('buildtool_depend', 'ament_python'), ('depend', 'rclpy'), ('depend', 'std_msgs'), ('depend', 'trajectory_msgs'), ('exec_depend', 'launch'), ('exec_depend', 'launch_ros'), ('exec_depend', 'gz-msgs10'), ('exec_depend', 'gz-transport13'), ('exec_depend', 'ros_gz_bridge'), ('exec_depend', 'geometry_msgs'), ('exec_depend', 'sensor_msgs'), ('exec_depend', 'rosgraph_msgs'), ('export', None)]
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    try: root=ET.fromstring(text)
    except Exception: errs.append("invalid xml"); return errs
    if root.tag!=ROOT_TAG or root.attrib!=ROOT_ATTRS: errs.append("root")
    if [(c.tag,(c.text or "").strip() or None) for c in root]!=ELEMENTS: errs.append("elements")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
