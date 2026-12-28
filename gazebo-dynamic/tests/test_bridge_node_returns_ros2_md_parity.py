import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(node_text,md):
 p=[]; ann={}
 for n in ast.walk(ast.parse(node_text)):
  if isinstance(n,ast.FunctionDef): ann[n.name]=ast.unparse(n.returns) if n.returns else None
 if ann!={"main":None,"__init__":None,"_send_q":None,"on_joint_cmd":None,"on_trajectory":None,"on_suction":None,"on_phase":None,"on_estop":None,"on_belt":None}: p.append("return annotation inventory")
 if "->" in md: p.append("md return anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node.replace("def main(args=None):","def main(args=None) -> None:"),md))
  self.assertTrue(problems(node,md+"\n-> None\n"))
if __name__=="__main__": unittest.main()
