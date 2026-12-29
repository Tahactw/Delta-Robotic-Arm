import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); degs=[len(list(ast.iter_child_nodes(n))) for n in ast.walk(tree)]
 if (len(degs),max(degs),sum(degs),sorted(collections.Counter(degs).items()))!=(641, 16, 640, [(0, 266), (1, 223), (2, 96), (3, 38), (4, 6), (5, 2), (6, 3), (7, 5), (8, 1), (16, 1)]): p.append("ast-degree inventory")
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
