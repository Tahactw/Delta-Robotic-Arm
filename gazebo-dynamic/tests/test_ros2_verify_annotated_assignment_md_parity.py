import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; ann=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.AnnAssign)]
 inv=(len(ann),sorted(set(root(n.target) for n in ann)))
 if inv!=(5, ['artifacts', 'cases', 'errors', 'rcl_hits', 'warnings']): p.append("annotated-assignment inventory")
 if re.search(r"\bannotated-assignment\b",md): p.append("md annotated-assignment anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz: int = 1\n",md))
  self.assertTrue(problems(src,md+"\nannotated-assignment\n"))
if __name__=="__main__": unittest.main()
