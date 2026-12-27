import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(node_text,md):
 p=[]; handlers=[ast.unparse(n.type) if n.type else None for n in ast.walk(ast.parse(node_text)) if isinstance(n,ast.ExceptHandler)]
 if handlers!=["ValueError"]*5: p.append("handler inventory")
 if "ValueError" in md or "except" in md.lower(): p.append("md exception anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node.replace("except ValueError","except Exception",1),md))
  self.assertTrue(problems(node,md+"\nValueError\n"))
if __name__=="__main__": unittest.main()
