import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.BoolOp) for v in n.values))
 if roots!=["'.git' in path.parts", "'ROS2_VERIFY' not in rel", "'rcl' in sdf.lower()", "'results' in path.parts", "'ros2' in sdf.lower()", "'ros2_verify' not in rel", 'any', 'not path.is_file()', 'path.name in ROS2_ARTIFACT_NAMES', 're']: p.append("boolop inventory")
 if re.search(r"\bbool-op\b",md): p.append("md bool-op anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=zz and zz\n",md))
  self.assertTrue(problems(src,md+"\nbool-op\n"))
if __name__=="__main__": unittest.main()
