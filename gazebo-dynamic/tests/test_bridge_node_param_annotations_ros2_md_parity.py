import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def ann(text):
 out={}
 for n in ast.walk(ast.parse(text)):
  if isinstance(n,ast.FunctionDef): out[n.name]={a.arg:(ast.unparse(a.annotation) if a.annotation else None) for a in n.args.posonlyargs+n.args.args+n.args.kwonlyargs}
 return out
def problems(node_text,md):
 p=[]
 if ann(node_text)!={"main":{"args":None},"__init__":{"self":None},"_send_q":{"self":None,"q":None},"on_joint_cmd":{"self":None,"msg":None},"on_trajectory":{"self":None,"msg":None},"on_suction":{"self":None,"msg":None},"on_phase":{"self":None,"msg":None},"on_estop":{"self":None,"msg":None},"on_belt":{"self":None,"msg":None}}: p.append("param annotation inventory")
 if ": " in md and "args:" in md: p.append("md param-type anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node.replace("def main(args=None):","def main(args: list = None):"),md))
  self.assertTrue(problems(node,md+"\nargs: list\n"))
if __name__=="__main__": unittest.main()
