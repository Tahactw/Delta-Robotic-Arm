import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); sizes=sorted(sum(1 for _ in ast.walk(n)) for n in ast.walk(tree))
 if (len(sizes),max(sizes),sum(sizes),sorted(collections.Counter(sizes).items()))!=(641, 641, 3772, [(1, 266), (2, 176), (3, 27), (4, 12), (5, 27), (6, 12), (7, 13), (8, 22), (9, 16), (10, 4), (11, 8), (12, 7), (13, 9), (14, 3), (15, 3), (16, 3), (17, 2), (18, 1), (19, 3), (20, 2), (21, 2), (22, 4), (23, 1), (25, 1), (26, 1), (29, 1), (30, 2), (32, 3), (33, 1), (35, 1), (42, 1), (69, 1), (79, 1), (97, 1), (107, 1), (120, 1), (182, 1), (641, 1)]): p.append("ast-subtree inventory")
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
