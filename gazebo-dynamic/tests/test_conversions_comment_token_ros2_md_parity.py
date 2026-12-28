import io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; comments=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.COMMENT]
 if (len(comments),sum(len(c) for c in comments))!=(13, 862): p.append("comment-token inventory")
 if re.search(r"\bcomment-token\b",md): p.append("md comment-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n# zz\n",md))
  self.assertTrue(problems(src,md+"\ncomment-token\n"))
if __name__=="__main__": unittest.main()
