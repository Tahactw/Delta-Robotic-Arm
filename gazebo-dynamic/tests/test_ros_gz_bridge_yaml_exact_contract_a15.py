"""Static exact-pin contract gazebo-dynamic/ros2/config/ros_gz_bridge.yaml (#673)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ros2" / "config" / "ros_gz_bridge.yaml"
EXPECTED_SIZE = 759
EXPECTED_SHA256 = "d3c618351af86ba3448954934cff59c8d5205c0ba51d2adf30b271e479c783b0"
HEADINGS = ['# ros_gz_bridge topics (ROS2-prep r1, #80). Existing gz-transport', '# seams from the plugin/main.py map 1:1; no topic renames in sim.', '# joint_cmd: main.py -> plugin (Vector3d qdes). suction/phase are', '# StringMsg control channels kept gz-side until a ROS2 node owns them.', '- ros_topic_name: "/delta/joint_cmd"', '  gz_topic_name: "/delta/joint_cmd"', '  ros_type_name: "geometry_msgs/msg/Vector3"', '  gz_type_name: "gz.msgs.Vector3d"', '  direction: ROS_TO_GZ', '- ros_topic_name: "/clock"', '  gz_topic_name: "/clock"', '  ros_type_name: "rosgraph_msgs/msg/Clock"', '  gz_type_name: "gz.msgs.Clock"', '  direction: GZ_TO_ROS', '- ros_topic_name: "/delta/camera/image"', '  gz_topic_name: "/camera"', '  ros_type_name: "sensor_msgs/msg/Image"', '  gz_type_name: "gz.msgs.Image"', '  direction: GZ_TO_ROS']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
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
