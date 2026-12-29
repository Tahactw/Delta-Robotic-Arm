import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); widths=[n.end_col_offset-n.col_offset for n in ast.walk(tree) if hasattr(n,'col_offset') and getattr(n,'end_col_offset',None) is not None]
 if (len(widths),max(widths),sum(widths),sorted(collections.Counter(widths).items()))!=(415, 67, 7540, [(1, 26), (2, 12), (3, 27), (4, 52), (5, 5), (6, 20), (7, 6), (8, 12), (9, 9), (10, 15), (11, 8), (12, 10), (13, 11), (14, 14), (15, 14), (16, 8), (17, 15), (18, 10), (19, 6), (20, 7), (21, 9), (22, 5), (23, 2), (24, 10), (25, 14), (26, 2), (27, 5), (28, 3), (30, 2), (32, 3), (35, 1), (36, 1), (37, 2), (38, 1), (39, 2), (41, 3), (42, 5), (43, 3), (44, 2), (45, 3), (46, 2), (47, 3), (48, 3), (51, 1), (52, 4), (53, 5), (54, 3), (55, 3), (56, 5), (57, 2), (58, 2), (59, 2), (60, 3), (61, 1), (62, 3), (63, 1), (64, 1), (65, 3), (66, 1), (67, 2)]): p.append("ast-width inventory")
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
