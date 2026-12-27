import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; count=sum(isinstance(n,ast.Pass) for n in ast.walk(ast.parse(src_text)))
 if count!=0: p.append("pass-statement inventory")
 if re.search(r"\bpass-statement\b",md): p.append("md pass-statement anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nif zz:\n pass\n",md))
  self.assertTrue(problems(src,md+"\npass-statement\n"))
if __name__=="__main__": unittest.main()
