import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); spans=[(n.end_lineno-n.lineno+1) for n in ast.walk(tree) if hasattr(n,'lineno') and getattr(n,'end_lineno',None)]
 if (len(spans),max(spans),sum(spans),sorted(collections.Counter(spans).items()))!=(809, 61, 1053, [(1, 770), (2, 19), (3, 2), (4, 5), (5, 3), (7, 2), (9, 1), (10, 1), (14, 2), (21, 1), (26, 1), (35, 1), (61, 1)]): p.append("ast-span inventory")
 if re.search(r"\bast-span\b",md): p.append("md ast-span anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-span\n"))
if __name__=="__main__": unittest.main()
