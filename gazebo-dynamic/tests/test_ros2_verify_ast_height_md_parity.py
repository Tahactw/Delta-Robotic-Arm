import ast,collections,os,re,sys,unittest
sys.setrecursionlimit(10000)
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); heights=[]
 def h(n):
  kids=list(ast.iter_child_nodes(n)); v=0 if not kids else 1+max(h(c) for c in kids); heights.append(v); return v
 h(tree)
 if (len(heights),max(heights),sum(heights),sorted(collections.Counter(heights).items()))!=(1228, 11, 1610, [(0, 544), (1, 310), (2, 135), (3, 96), (4, 62), (5, 35), (6, 23), (7, 13), (8, 4), (9, 3), (10, 2), (11, 1)]): p.append("ast-height inventory")
 if re.search(r"\bast-height\b",md): p.append("md ast-height anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-height\n"))
if __name__=="__main__": unittest.main()
