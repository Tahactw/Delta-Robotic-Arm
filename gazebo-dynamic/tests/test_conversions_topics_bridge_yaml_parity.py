import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros_gz_bridge.yaml")
def problems(conv_text,yaml_text):
 p=[]; topics={}
 for n in ast.parse(conv_text).body:
  if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and "TOPIC" in n.targets[0].id:
   topics[n.targets[0].id]=ast.literal_eval(n.value)
 if topics!={"BELT_GZ_TOPIC":"/model/conveyor/link/belt/track_cmd_vel"}: p.append("conversions topic constants")
 ros=re.findall(r'ros_topic_name: "([^"]+)"',yaml_text)
 gz=re.findall(r'gz_topic_name: "([^"]+)"',yaml_text)
 if ros!=["/delta/joint_cmd","/clock","/delta/camera/image"]: p.append("yaml ros topics")
 if gz!=["/delta/joint_cmd","/clock","/camera"]: p.append("yaml gz topics")
 # Exact divergence: belt gz topic constant is bridged by bridge_node,
 # not by ros_gz_bridge.yaml.
 if topics.get("BELT_GZ_TOPIC") in ros+gz: p.append("belt divergence changed")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(YAML).read()),[])
 def test_mutations(self):
  conv,y=open(CONV).read(),open(YAML).read()
  self.assertTrue(problems(conv.replace("track_cmd_vel","belt_cmd"),y))
  self.assertTrue(problems(conv,y.replace('gz_topic_name: "/camera"','gz_topic_name: "/model/conveyor/link/belt/track_cmd_vel"')))
if __name__=="__main__": unittest.main()
