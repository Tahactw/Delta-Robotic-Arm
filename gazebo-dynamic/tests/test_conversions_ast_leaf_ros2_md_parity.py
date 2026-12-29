import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); leaves=[type(n).__name__ for n in ast.walk(tree) if not list(ast.iter_child_nodes(n))]
 if (len(leaves),sorted(collections.Counter(leaves).items()))!=(266, [('And', 1), ('Constant', 53), ('Eq', 1), ('Gt', 1), ('In', 1), ('Load', 147), ('Lt', 1), ('LtE', 4), ('Not', 11), ('NotEq', 2), ('Or', 4), ('Store', 26), ('USub', 3), ('alias', 1), ('arg', 10)]): p.append("ast-leaf inventory")
 if re.search(r"\bast-leaf\b",md): p.append("md ast-leaf anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-leaf\n"))
if __name__=="__main__": unittest.main()
