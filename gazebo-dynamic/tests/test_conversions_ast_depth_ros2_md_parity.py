import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); out=[]; stack=[(tree,0)]
 while stack:
  node,depth=stack.pop(); out.append(depth)
  for child in ast.iter_child_nodes(node): stack.append((child,depth+1))
 if (max(out),sorted(collections.Counter(out).items()),len(out))!=(9, [(0, 1), (1, 16), (2, 57), (3, 90), (4, 107), (5, 120), (6, 120), (7, 74), (8, 39), (9, 17)], 641): p.append("ast-depth inventory")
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
