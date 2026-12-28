import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; ws=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.While)]
 inv=(len(ws),sorted(set(root(n.test) for n in ws)))
 if inv!=(0, []): p.append("while-loop inventory")
 if re.search(r"\bwhile-loop\b",md): p.append("md while-loop anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nwhile zz:\n pass\n",md))
  self.assertTrue(problems(src,md+"\nwhile-loop\n"))
if __name__=="__main__": unittest.main()
