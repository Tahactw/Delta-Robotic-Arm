import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; counts=(sum(isinstance(n,ast.Break) for n in ast.walk(ast.parse(src_text))),sum(isinstance(n,ast.Continue) for n in ast.walk(ast.parse(src_text))))
 if counts!=(0, 1): p.append("loop-control inventory")
 if re.search(r"\bloop-control\b",md): p.append("md loop-control anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nfor zz in []:\n break\n",md))
  self.assertTrue(problems(src,md+"\nloop-control\n"))
if __name__=="__main__": unittest.main()
