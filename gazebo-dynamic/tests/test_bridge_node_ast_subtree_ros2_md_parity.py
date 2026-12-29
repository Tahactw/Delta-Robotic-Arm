import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); sizes=sorted(sum(1 for _ in ast.walk(n)) for n in ast.walk(tree))
 if (len(sizes),max(sizes),sum(sizes),sorted(collections.Counter(sizes).items()))!=(621, 621, 4596, [(1, 267), (2, 126), (3, 23), (4, 58), (5, 23), (6, 17), (7, 17), (8, 8), (9, 10), (10, 8), (12, 5), (13, 16), (14, 13), (15, 1), (16, 2), (17, 6), (18, 1), (21, 2), (22, 1), (31, 1), (32, 1), (35, 1), (40, 1), (46, 3), (48, 1), (50, 3), (60, 1), (62, 1), (177, 1), (535, 1), (596, 1), (621, 1)]): p.append("ast-subtree inventory")
 if re.search(r"\bast-subtree\b",md): p.append("md ast-subtree anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-subtree\n"))
if __name__=="__main__": unittest.main()
