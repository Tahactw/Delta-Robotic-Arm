import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def raised(text):
 out=[]
 for n in ast.walk(ast.parse(text)):
  if isinstance(n,ast.Raise):
   out.append(n.exc.func.id if isinstance(n.exc,ast.Call) and isinstance(n.exc.func,ast.Name) else "bare/other")
 return out
def problems(node_text,md):
 p=[]
 if raised(node_text)!=[]: p.append("raised set not empty")
 for w in ["ValueError","TypeError","RuntimeError","Exception"]:
  if w in md: p.append("md exception anchor "+w)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node+"\nraise ValueError('x')\n",md))
  self.assertTrue(problems(node,md+"\nValueError\n"))
if __name__=="__main__": unittest.main()
