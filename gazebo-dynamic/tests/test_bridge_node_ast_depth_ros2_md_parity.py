import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); out=[]; stack=[(tree,0)]
 while stack:
  node,depth=stack.pop(); out.append(depth)
  for child in ast.iter_child_nodes(node): stack.append((child,depth+1))
 if (max(out),sorted(collections.Counter(out).items()),len(out))!=(12, [(0, 1), (1, 5), (2, 27), (3, 33), (4, 46), (5, 76), (6, 125), (7, 134), (8, 78), (9, 49), (10, 23), (11, 18), (12, 6)], 621): p.append("ast-depth inventory")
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
