import ast,collections,os,re,sys,unittest
sys.setrecursionlimit(10000)
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); heights=[]
 def h(n):
  kids=list(ast.iter_child_nodes(n)); v=0 if not kids else 1+max(h(c) for c in kids); heights.append(v); return v
 h(tree)
 if (len(heights),max(heights),sum(heights),sorted(collections.Counter(heights).items()))!=(641, 9, 840, [(0, 266), (1, 181), (2, 76), (3, 46), (4, 29), (5, 19), (6, 14), (7, 7), (8, 2), (9, 1)]): p.append("ast-height inventory")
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
