import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.BinOp) for v in (n.left,n.right)))
 if roots!=["'FAIL '", "'base'", "'missing'", 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'base', 'missing', 'name', 'rel', 'root', 'str', 'work', "{'/model/conveyor/link/belt/track_cmd_vel'}"]: p.append("binop inventory")
 if re.search(r"\bbinop\b",md): p.append("md binop anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=zz+zz\n",md))
  self.assertTrue(problems(src,md+"\nbinop\n"))
if __name__=="__main__": unittest.main()
