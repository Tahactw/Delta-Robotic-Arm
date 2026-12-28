import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(n.operand) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.UnaryOp)))
 if roots!=['0.9', '1.0', 'BELT_MIN <= v <= BELT_MAX', 'Q_MIN <= v <= Q_MAX', 'TORQUE_CAP_NM', 'allow_empty', 'isinstance', 'math', 'text']: p.append("unary inventory")
 if re.search(r"\bunary\b",md): p.append("md unary anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=not zz\n",md))
  self.assertTrue(problems(src,md+"\nunary\n"))
if __name__=="__main__": unittest.main()
