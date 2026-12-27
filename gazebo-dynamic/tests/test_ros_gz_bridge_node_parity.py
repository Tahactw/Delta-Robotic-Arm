import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros_gz_bridge.yaml")
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
def problems(yaml_text,node_text):
 p=[]
 for s in ('ros_topic_name: "/delta/joint_cmd"','gz_topic_name: "/delta/joint_cmd"',
           'ros_type_name: "geometry_msgs/msg/Vector3"','gz_type_name: "gz.msgs.Vector3d"',
           "direction: ROS_TO_GZ",'ros_topic_name: "/clock"','ros_type_name: "rosgraph_msgs/msg/Clock"',
           'gz_type_name: "gz.msgs.Clock"','ros_topic_name: "/delta/camera/image"',
           'gz_topic_name: "/camera"','ros_type_name: "sensor_msgs/msg/Image"','gz_type_name: "gz.msgs.Image"'):
  if s not in yaml_text: p.append(s)
 if yaml_text.count("direction: GZ_TO_ROS")!=2: p.append("GZ_TO_ROS count")
 if "suction/phase are" not in yaml_text or "kept gz-side" not in yaml_text: p.append("gz-side comment")
 tree=ast.parse(node_text); adv={}
 for n in ast.walk(tree):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=="advertise" and len(n.args)==2:
   try: adv[ast.literal_eval(n.args[0])]=n.args[1].id
   except Exception: pass
 if adv.get("/delta/joint_cmd")!="Vector3d": p.append("joint_cmd advertise")
 if adv.get("/delta/suction")!="StringMsg": p.append("suction advertise")
 if adv.get("/delta/phase")!="StringMsg": p.append("phase advertise")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(YAML).read(),open(NODE).read()),[])
 def test_mutations(self):
  y,n=open(YAML).read(),open(NODE).read()
  self.assertTrue(problems(y.replace("gz.msgs.Vector3d","gz.msgs.Vector3f"),n))
  self.assertTrue(problems(y,n.replace('advertise("/delta/suction", StringMsg)','advertise("/delta/suction", Boolean)')))
  self.assertTrue(problems(y.replace("direction: GZ_TO_ROS","direction: ROS_TO_GZ",1),n))
if __name__=="__main__": unittest.main()
