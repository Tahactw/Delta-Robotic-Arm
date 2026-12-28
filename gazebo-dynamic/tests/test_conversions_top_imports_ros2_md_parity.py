import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]; mods=[]
 for n in ast.parse(conv_text).body:
  if isinstance(n,ast.Import): mods+=[a.name.split(".")[0] for a in n.names]
  elif isinstance(n,ast.ImportFrom): mods.append(("." if n.level else "")+(n.module or "").split(".")[0])
 if mods!=["math"]: p.append("top import inventory")
 if "math" in md: p.append("md import anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("import math","import math, json"),md))
  self.assertTrue(problems(conv,md+"\nmath\n"))
if __name__=="__main__": unittest.main()
