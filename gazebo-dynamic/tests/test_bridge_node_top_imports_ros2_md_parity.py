import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def top_imports(text):
 mods=[]
 for n in ast.parse(text).body:
  if isinstance(n,ast.Import): mods+=[a.name.split(".")[0] for a in n.names]
  elif isinstance(n,ast.ImportFrom): mods.append(("." if n.level else "")+(n.module or "").split(".")[0])
 return mods
def problems(node_text,md):
 p=[]
 if top_imports(node_text)!=[".conversions",".conversions"]: p.append("top import inventory")
 # Deferred stack imports are not top-level; conversions unanchored in MD.
 if "conversions" in md: p.append("md import anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems("import rclpy\n"+node,md))
  self.assertTrue(problems(node,md+"\nconversions\n"))
if __name__=="__main__": unittest.main()
