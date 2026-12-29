import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; nums=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NUMBER]
 if (len(nums),sorted(collections.Counter(nums).items()))!=(9, [('0.9', 1), ('1.0', 2), ('1.40', 1), ('1.9', 1), ('127', 1), ('3', 1), ('32', 1), ('64', 1)]): p.append("number-token inventory")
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
