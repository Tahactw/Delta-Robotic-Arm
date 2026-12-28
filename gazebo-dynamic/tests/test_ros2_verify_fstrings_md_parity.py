import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v.value) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.JoinedStr) for v in n.values if isinstance(v,ast.FormattedValue)))
 if roots!=["'PASS' if ok else 'FAIL ' + str(errors)", "'PASS' if ok else 'FAIL'", 'error', 'errors', 'exc', 'name', 'rel', 'sorted', 'warning']: p.append("fstring inventory")
 if "f-string" in md: p.append("md f-string anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=f'{zz}'\n",md))
  self.assertTrue(problems(src,md+"\nf-string\n"))
if __name__=="__main__": unittest.main()
