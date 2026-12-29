import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); counts=[t.string.count('_') for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(counts),max(counts),sum(counts),sorted(collections.Counter(counts).items()))!=(367, 4, 58, [(0, 325), (1, 34), (2, 4), (4, 4)]): p.append("identifier-underscore inventory")
 if re.search(r"\bidentifier-underscore\b",md): p.append("md identifier-underscore anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-underscore\n"))
if __name__=="__main__": unittest.main()
