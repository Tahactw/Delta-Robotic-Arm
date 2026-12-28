import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; lists=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.List)]
 if (len(lists),sorted(len(n.elts) for n in lists))!=(7, [0, 0, 0, 0, 0, 2, 5]): p.append("list-literal inventory")
 if re.search(r"\blist-literal\b",md): p.append("md list-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=[1,2]\n",md))
  self.assertTrue(problems(src,md+"\nlist-literal\n"))
if __name__=="__main__": unittest.main()
