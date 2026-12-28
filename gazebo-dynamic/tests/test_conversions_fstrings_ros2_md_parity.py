import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v.value) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.JoinedStr) for v in n.values if isinstance(v,ast.FormattedValue)))
 if roots!=['BELT_MAX', 'BELT_MIN', 'JOINT_NAMES', 'MAX_NAME_LEN', 'Q_MAX', 'Q_MIN', 'len', 'name', 'names', 'tau', 'text', 'v', 'value', 'values']: p.append("fstring inventory")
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
