import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; nums=[n.value for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Constant) and isinstance(n.value,(int,float)) and not isinstance(n.value,bool)]
 if (len(nums),sorted(collections.Counter(repr(v) for v in nums).items()))!=(9, [('0.9', 1), ('1.0', 2), ('1.4', 1), ('1.9', 1), ('127', 1), ('3', 1), ('32', 1), ('64', 1)]): p.append("numeric-literal inventory")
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
