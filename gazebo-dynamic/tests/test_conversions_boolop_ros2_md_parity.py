import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.BoolOp) for v in n.values))
 if roots!=["c in ',\\n\\r'", 'isinstance', 'not allow_empty', 'not isinstance(tau, (int, float))', 'not isinstance(v, (int, float))', 'not isinstance(value, (int, float))', 'not text', 'ord(c) < 32', 'ord(c) == 127']: p.append("boolop inventory")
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
