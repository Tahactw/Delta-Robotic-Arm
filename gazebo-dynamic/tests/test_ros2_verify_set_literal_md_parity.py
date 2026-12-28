import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; sets=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Set)]
 if (len(sets),sorted(len(n.elts) for n in sets))!=(5, [1, 2, 3, 5, 8]): p.append("set-literal inventory")
 if re.search(r"\bset-literal\b",md): p.append("md set-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz={1,2}\n",md))
  self.assertTrue(problems(src,md+"\nset-literal\n"))
if __name__=="__main__": unittest.main()
