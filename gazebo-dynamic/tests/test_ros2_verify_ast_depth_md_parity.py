import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); out=[]; stack=[(tree,0)]
 while stack:
  node,depth=stack.pop(); out.append(depth)
  for child in ast.iter_child_nodes(node): stack.append((child,depth+1))
 if (max(out),sorted(collections.Counter(out).items()),len(out))!=(11, [(0, 1), (1, 19), (2, 74), (3, 144), (4, 207), (5, 254), (6, 234), (7, 149), (8, 84), (9, 48), (10, 9), (11, 5)], 1228): p.append("ast-depth inventory")
 if re.search(r"\bast-depth\b",md): p.append("md ast-depth anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-depth\n"))
if __name__=="__main__": unittest.main()
