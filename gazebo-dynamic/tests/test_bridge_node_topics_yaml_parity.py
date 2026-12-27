import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros_gz_bridge.yaml")
def problems(node_text,yaml_text):
 p=[]
 topics={n.value for n in ast.walk(ast.parse(node_text))
         if isinstance(n,ast.Constant) and isinstance(n.value,str) and n.value.startswith("/delta/")}
 if topics!={"/delta/belt_cmd_vel","/delta/estop","/delta/joint_cmd","/delta/phase","/delta/phase_cmd","/delta/suction","/delta/suction_cmd","/delta/trajectory"}: p.append("node topics")
 ros=re.findall(r'ros_topic_name: "([^"]+)"',yaml_text)
 gz=re.findall(r'gz_topic_name: "([^"]+)"',yaml_text)
 if ros!=["/delta/joint_cmd","/clock","/delta/camera/image"]: p.append("yaml ros")
 if gz!=["/delta/joint_cmd","/clock","/camera"]: p.append("yaml gz")
 if topics & set(ros+gz)!={"/delta/joint_cmd"}: p.append("overlap divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(YAML).read()),[])
 def test_mutations(self):
  node,y=open(NODE).read(),open(YAML).read()
  self.assertTrue(problems(node.replace('"/delta/estop"','"/delta/stop"'),y))
  self.assertTrue(problems(node,y.replace('ros_topic_name: "/clock"','ros_topic_name: "/delta/estop"')))
if __name__=="__main__": unittest.main()
