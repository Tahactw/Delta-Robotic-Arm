import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); leaves=[type(n).__name__ for n in ast.walk(tree) if not list(ast.iter_child_nodes(n))]
 if (len(leaves),sorted(collections.Counter(leaves).items()))!=(267, [('Constant', 32), ('Eq', 1), ('Load', 173), ('Not', 1), ('Return', 1), ('Store', 21), ('alias', 22), ('arg', 16)]): p.append("ast-leaf inventory")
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
