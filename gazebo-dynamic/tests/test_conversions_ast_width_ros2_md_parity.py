import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); widths=[n.end_col_offset-n.col_offset for n in ast.walk(tree) if hasattr(n,'col_offset') and getattr(n,'end_col_offset',None) is not None]
 if (len(widths),max(widths),sum(widths),sorted(collections.Counter(widths).items()))!=(428, 78, 7953, [(-46, 1), (1, 25), (2, 11), (3, 52), (4, 31), (5, 30), (6, 14), (7, 9), (8, 15), (9, 9), (10, 32), (11, 13), (12, 13), (13, 14), (14, 5), (15, 3), (16, 5), (17, 5), (18, 6), (19, 4), (20, 4), (21, 5), (22, 1), (23, 5), (24, 3), (25, 4), (26, 1), (27, 4), (28, 2), (29, 4), (30, 2), (31, 3), (33, 3), (34, 3), (35, 2), (36, 1), (37, 4), (38, 3), (39, 4), (41, 2), (43, 2), (44, 3), (45, 3), (46, 2), (47, 2), (49, 2), (50, 2), (51, 3), (52, 1), (53, 2), (54, 1), (55, 3), (56, 2), (57, 4), (58, 2), (59, 4), (60, 2), (61, 2), (62, 3), (63, 6), (64, 2), (65, 2), (67, 2), (68, 4), (69, 2), (70, 2), (72, 2), (73, 2), (74, 1), (78, 1)]): p.append("ast-width inventory")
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
