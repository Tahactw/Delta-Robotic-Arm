import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(node_text,md):
 p=[]; tree=ast.parse(node_text)
 top=[n.name for n in tree.body if isinstance(n,ast.ClassDef)]
 nested=[n.name for n in ast.walk(tree) if isinstance(n,ast.ClassDef)]
 if top!=[]: p.append("top-level classes")
 if nested!=["DeltaBridge"]: p.append("nested class inventory")
 # Divergence: the only class name has no anchor in ROS2.md.
 if "DeltaBridge" in md: p.append("class anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node.replace("class DeltaBridge","class Bridge"),md))
  self.assertTrue(problems(node,md+"\nDeltaBridge\n"))
if __name__=="__main__": unittest.main()
