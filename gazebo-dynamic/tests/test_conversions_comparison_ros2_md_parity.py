import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Compare) for v in [n.left]+n.comparators))
 if roots!=["',\\n\\r'", '127', '3', '32', 'BELT_MAX', 'BELT_MIN', 'MAX_NAME_LEN', 'Q_MAX', 'Q_MIN', 'c', 'len', 'ord', 'sorted', 'v']: p.append("comparison inventory")
 if re.search(r"\bcomparison\b",md): p.append("md comparison anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=zz==zz\n",md))
  self.assertTrue(problems(src,md+"\ncomparison\n"))
if __name__=="__main__": unittest.main()
