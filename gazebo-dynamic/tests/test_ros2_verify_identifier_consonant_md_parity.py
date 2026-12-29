import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string.lower() if ch.isalpha() and ch not in "aeiou") for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(367, 12, 1413, [(0, 3), (1, 20), (2, 67), (3, 82), (4, 107), (5, 25), (6, 38), (7, 8), (8, 1), (9, 2), (10, 7), (11, 4), (12, 3)]): p.append("identifier-consonant inventory")
 if re.search(r"\bidentifier-consonant\b",md): p.append("md identifier-consonant anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-consonant\n"))
if __name__=="__main__": unittest.main()
