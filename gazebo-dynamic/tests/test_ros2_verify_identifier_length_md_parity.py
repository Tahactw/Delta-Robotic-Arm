import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); lens=[len(t.string) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(lens),max(lens),sum(lens),sorted(collections.Counter(lens).items()))!=(367, 22, 2188, [(1, 8), (2, 15), (3, 51), (4, 79), (5, 25), (6, 72), (7, 23), (8, 48), (9, 13), (10, 10), (11, 3), (12, 4), (14, 1), (15, 1), (16, 5), (18, 5), (19, 2), (22, 2)]): p.append("identifier-length inventory")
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
