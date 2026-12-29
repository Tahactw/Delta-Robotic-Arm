import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string.lower() if ch.isalpha() and ch not in "aeiou") for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(191, 13, 662, [(1, 49), (2, 26), (3, 46), (4, 8), (5, 23), (6, 20), (7, 12), (8, 1), (10, 4), (11, 1), (13, 1)]): p.append("identifier-consonant inventory")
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
