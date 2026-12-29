import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); cols=[n.col_offset for n in ast.walk(tree) if hasattr(n,'col_offset')]
 if (len(cols),max(cols),sum(cols),sorted(collections.Counter(cols).items()))!=(415, 75, 10051, [(0, 6), (3, 2), (4, 20), (8, 20), (9, 1), (11, 3), (12, 84), (14, 1), (15, 3), (16, 76), (17, 4), (19, 8), (20, 11), (21, 5), (22, 3), (23, 1), (25, 8), (26, 7), (27, 6), (28, 6), (29, 13), (30, 3), (31, 6), (32, 1), (35, 5), (36, 3), (37, 23), (38, 4), (39, 4), (40, 3), (41, 7), (42, 8), (43, 1), (44, 7), (45, 3), (46, 3), (47, 2), (48, 5), (51, 1), (52, 6), (54, 4), (56, 3), (57, 5), (58, 3), (59, 2), (61, 1), (62, 1), (63, 3), (64, 3), (65, 2), (66, 2), (67, 1), (74, 1), (75, 1)]): p.append("ast-column inventory")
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
