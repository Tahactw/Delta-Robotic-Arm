import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); leaves=[type(n).__name__ for n in ast.walk(tree) if not list(ast.iter_child_nodes(n))]
 if (len(leaves),sorted(collections.Counter(leaves).items()))!=(544, [('Add', 4), ('And', 1), ('BitOr', 1), ('Constant', 123), ('Continue', 1), ('Div', 9), ('Eq', 2), ('In', 6), ('Load', 315), ('Not', 4), ('NotEq', 3), ('NotIn', 3), ('Or', 3), ('Store', 60), ('alias', 8), ('arguments', 1)]): p.append("ast-leaf inventory")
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
