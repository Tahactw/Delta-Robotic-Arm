import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); widths=[n.end_col_offset-n.col_offset for n in ast.walk(tree) if hasattr(n,'col_offset') and getattr(n,'end_col_offset',None) is not None]
 if (len(widths),max(widths),sum(widths),sorted(collections.Counter(widths).items()))!=(809, 139, 17188, [(-41, 1), (-10, 1), (1, 33), (2, 21), (3, 54), (4, 75), (5, 24), (6, 66), (7, 17), (8, 51), (9, 39), (10, 26), (11, 17), (12, 17), (13, 12), (14, 10), (15, 18), (16, 24), (17, 5), (18, 14), (19, 11), (20, 14), (21, 8), (22, 12), (23, 16), (24, 11), (25, 6), (26, 15), (27, 11), (28, 4), (29, 5), (30, 8), (31, 7), (32, 12), (33, 5), (34, 2), (35, 4), (36, 2), (37, 1), (38, 1), (39, 2), (40, 2), (41, 3), (43, 2), (44, 2), (45, 5), (46, 3), (47, 1), (48, 1), (49, 1), (50, 3), (51, 2), (52, 2), (53, 2), (54, 2), (55, 3), (56, 1), (57, 2), (58, 4), (59, 1), (60, 1), (64, 5), (65, 3), (66, 4), (67, 3), (68, 1), (69, 3), (70, 3), (72, 3), (73, 2), (74, 2), (75, 1), (76, 3), (77, 5), (80, 2), (81, 3), (83, 4), (84, 2), (85, 3), (86, 2), (88, 1), (89, 1), (90, 3), (91, 4), (92, 1), (95, 1), (96, 1), (97, 2), (99, 2), (103, 2), (109, 3), (113, 1), (118, 1), (120, 2), (126, 2), (135, 2), (139, 1)]): p.append("ast-width inventory")
 if re.search(r"\bast-width\b",md): p.append("md ast-width anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-width\n"))
if __name__=="__main__": unittest.main()
