import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(n.value) for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.Yield,ast.YieldFrom)) and n.value is not None))
 if roots!=[]: p.append("yield inventory")
 if re.search(r"\byield\b",md): p.append("md yield anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef zz():\n yield zz\n",md))
  self.assertTrue(problems(src,md+"\nyield\n"))
if __name__=="__main__": unittest.main()
