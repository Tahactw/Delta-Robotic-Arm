import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); degs=[len(list(ast.iter_child_nodes(n))) for n in ast.walk(tree)]
 if (len(degs),max(degs),sum(degs),sorted(collections.Counter(degs).items()))!=(1228, 31, 1227, [(0, 544), (1, 378), (2, 181), (3, 101), (4, 7), (5, 7), (6, 2), (7, 2), (8, 1), (10, 1), (12, 1), (15, 1), (19, 1), (31, 1)]): p.append("ast-degree inventory")
 if re.search(r"\bast-degree\b",md): p.append("md ast-degree anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-degree\n"))
if __name__=="__main__": unittest.main()
