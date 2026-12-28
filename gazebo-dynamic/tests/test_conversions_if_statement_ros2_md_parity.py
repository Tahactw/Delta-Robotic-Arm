import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; ifs=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.If)]
 inv=(len(ifs),sorted(set(root(n.test) for n in ifs)))
 if inv!=(14, ['any', 'isinstance(tau, bool) or not isinstance(tau, (int, float))', 'isinstance(v, bool) or not isinstance(v, (int, float))', 'isinstance(value, bool) or not isinstance(value, (int, float))', 'len(items) != 3', 'len(text) > MAX_NAME_LEN', 'not BELT_MIN <= v <= BELT_MAX', 'not Q_MIN <= v <= Q_MAX', 'not isinstance(text, str)', 'not math.isfinite(tau)', 'not math.isfinite(v)', 'not text and (not allow_empty)', 'sorted(names) != sorted(JOINT_NAMES)']): p.append("if-statement inventory")
 if re.search(r"\bif-statement\b",md): p.append("md if-statement anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nif zz:\n pass\n",md))
  self.assertTrue(problems(src,md+"\nif-statement\n"))
if __name__=="__main__": unittest.main()
