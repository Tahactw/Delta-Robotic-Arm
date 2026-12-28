import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(node_text,md):
 p=[]; sig={}
 for n in ast.walk(ast.parse(node_text)):
  if isinstance(n,ast.FunctionDef):
   sig[n.name]=[a.arg for a in n.args.args]+[a.arg for a in n.args.kwonlyargs]
 if sig!={"main":["args"],"__init__":["self"],"_send_q":["self","q"],"on_joint_cmd":["self","msg"],"on_trajectory":["self","msg"],"on_suction":["self","msg"],"on_phase":["self","msg"],"on_estop":["self","msg"],"on_belt":["self","msg"]}: p.append("param inventory")
 # Divergence: no parameter name is word-anchored in ROS2.md.
 for w in ["args","q","msg"]:
  if re.search(r"\b"+w+r"\b",md): p.append("md param anchor "+w)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node.replace("def _send_q(self, q)","def _send_q(self, q_cmd)"),md))
  self.assertTrue(problems(node,md+"\nmsg\n"))
if __name__=="__main__": unittest.main()
