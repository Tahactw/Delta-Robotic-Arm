import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.IfExp) for v in (n.body,n.orelse)))
 if roots!=["'FAIL ' + str(errors)", "'FAIL'", "'PASS'", '0', '1']: p.append("conditional inventory")
 if re.search(r"\bconditional\b",md): p.append("md conditional anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=zz if zz else zz\n",md))
  self.assertTrue(problems(src,md+"\nconditional\n"))
if __name__=="__main__": unittest.main()
