import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; nums=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NUMBER]
 if (len(nums),sorted(collections.Counter(nums).items()))!=(22, [('0', 8), ('1', 8), ('2', 4), ('3', 1), ('4', 1)]): p.append("number-token inventory")
 if re.search(r"\bnumber-token\b",md): p.append("md number-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=99\n",md))
  self.assertTrue(problems(src,md+"\nnumber-token\n"))
if __name__=="__main__": unittest.main()
