import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); cols=[n.col_offset for n in ast.walk(tree) if hasattr(n,'col_offset')]
 if (len(cols),max(cols),sum(cols),sorted(collections.Counter(cols).items()))!=(809, 108, 18658, [(0, 25), (3, 2), (4, 88), (7, 27), (8, 102), (9, 8), (10, 4), (11, 27), (12, 57), (13, 12), (14, 14), (15, 28), (16, 23), (17, 12), (18, 16), (19, 16), (20, 22), (21, 16), (22, 13), (23, 8), (24, 25), (25, 12), (26, 13), (27, 8), (28, 6), (29, 5), (30, 11), (31, 11), (32, 6), (33, 9), (34, 9), (35, 2), (36, 3), (37, 11), (38, 3), (39, 6), (40, 2), (41, 5), (42, 6), (43, 8), (44, 2), (45, 5), (46, 6), (47, 5), (48, 2), (49, 5), (50, 4), (51, 4), (52, 4), (53, 8), (55, 2), (56, 2), (57, 7), (58, 3), (59, 2), (60, 2), (61, 2), (62, 1), (63, 3), (64, 3), (65, 6), (66, 2), (67, 3), (68, 4), (69, 2), (70, 8), (71, 4), (73, 2), (74, 3), (75, 3), (76, 1), (77, 1), (78, 1), (79, 3), (80, 3), (81, 1), (82, 1), (86, 1), (87, 3), (89, 2), (100, 1), (108, 1)]): p.append("ast-column inventory")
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
