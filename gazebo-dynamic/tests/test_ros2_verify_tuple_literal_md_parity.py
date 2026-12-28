import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tups=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Tuple)]
 if (len(tups),sorted(len(n.elts) for n in tups))!=(12, [2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4]): p.append("tuple-literal inventory")
 if re.search(r"\btuple-literal\b",md): p.append("md tuple-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=(1,2)\n",md))
  self.assertTrue(problems(src,md+"\ntuple-literal\n"))
if __name__=="__main__": unittest.main()
