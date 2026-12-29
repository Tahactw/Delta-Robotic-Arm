import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); sizes=sorted(sum(1 for _ in ast.walk(n)) for n in ast.walk(tree))
 if (len(sizes),max(sizes),sum(sizes),sorted(collections.Counter(sizes).items()))!=(1228, 1228, 7621, [(1, 544), (2, 305), (3, 14), (4, 59), (5, 50), (6, 44), (7, 28), (8, 30), (9, 19), (10, 17), (11, 16), (12, 10), (13, 15), (14, 14), (15, 7), (16, 2), (17, 3), (18, 6), (19, 2), (20, 7), (21, 4), (22, 1), (23, 3), (24, 4), (25, 2), (26, 4), (28, 4), (29, 2), (35, 2), (40, 1), (43, 1), (57, 1), (127, 1), (139, 1), (148, 1), (309, 1), (371, 1), (610, 1), (1228, 1)]): p.append("ast-subtree inventory")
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
