import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; nums=[n.value for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Constant) and isinstance(n.value,(int,float)) and not isinstance(n.value,bool)]
 if (len(nums),sorted(collections.Counter(repr(v) for v in nums).items()))!=(22, [('0', 8), ('1', 8), ('2', 4), ('3', 1), ('4', 1)]): p.append("numeric-literal inventory")
 if re.search(r"\bnumeric-literal\b",md): p.append("md numeric-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=99\n",md))
  self.assertTrue(problems(src,md+"\nnumeric-literal\n"))
if __name__=="__main__": unittest.main()
