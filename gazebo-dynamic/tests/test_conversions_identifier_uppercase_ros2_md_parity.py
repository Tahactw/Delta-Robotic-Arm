import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string if ch.isupper()) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(191, 11, 232, [(0, 150), (2, 16), (4, 6), (7, 6), (10, 9), (11, 4)]): p.append("identifier-uppercase inventory")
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
