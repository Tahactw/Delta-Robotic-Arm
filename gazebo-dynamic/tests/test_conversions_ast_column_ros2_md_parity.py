import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); cols=[n.col_offset for n in ast.walk(tree) if hasattr(n,'col_offset')]
 if (len(cols),max(cols),sum(cols),sorted(collections.Counter(cols).items()))!=(428, 79, 9061, [(0, 25), (4, 51), (7, 25), (8, 28), (10, 5), (11, 36), (12, 11), (14, 33), (15, 11), (16, 9), (17, 6), (18, 11), (19, 10), (20, 2), (21, 6), (22, 4), (23, 7), (24, 5), (25, 16), (26, 6), (27, 10), (28, 3), (29, 4), (30, 4), (31, 7), (32, 5), (33, 1), (34, 3), (35, 3), (36, 6), (37, 2), (38, 5), (39, 1), (40, 2), (41, 1), (43, 3), (44, 2), (45, 1), (46, 2), (47, 1), (48, 2), (49, 3), (50, 2), (51, 3), (52, 3), (53, 2), (54, 1), (55, 1), (56, 2), (57, 4), (58, 4), (59, 1), (60, 2), (61, 2), (62, 2), (63, 1), (64, 2), (65, 2), (66, 4), (67, 5), (68, 2), (69, 2), (70, 1), (73, 1), (79, 1)]): p.append("ast-column inventory")
 if re.search(r"\bast-column\b",md): p.append("md ast-column anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-column\n"))
if __name__=="__main__": unittest.main()
