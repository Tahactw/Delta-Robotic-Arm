import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string if ch.isupper()) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(367, 19, 323, [(0, 330), (1, 9), (2, 2), (3, 1), (6, 1), (8, 11), (15, 5), (16, 2), (17, 4), (19, 2)]): p.append("identifier-uppercase inventory")
 if re.search(r"\bidentifier-uppercase\b",md): p.append("md identifier-uppercase anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nZZ=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-uppercase\n"))
if __name__=="__main__": unittest.main()
