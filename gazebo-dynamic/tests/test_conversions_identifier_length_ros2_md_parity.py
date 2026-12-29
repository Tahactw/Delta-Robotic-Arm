import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); lens=[len(t.string) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(lens),max(lens),sum(lens),sorted(collections.Counter(lens).items()))!=(191, 20, 1144, [(1, 31), (2, 6), (3, 26), (4, 26), (5, 27), (6, 8), (7, 2), (8, 9), (9, 4), (10, 22), (11, 13), (12, 4), (13, 4), (14, 3), (17, 1), (18, 4), (20, 1)]): p.append("identifier-length inventory")
 if re.search(r"\bidentifier-length\b",md): p.append("md identifier-length anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-length\n"))
if __name__=="__main__": unittest.main()
