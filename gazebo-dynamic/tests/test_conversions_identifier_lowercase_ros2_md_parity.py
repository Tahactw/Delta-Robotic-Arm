import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string if ch.islower()) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(191, 18, 847, [(0, 25), (1, 37), (3, 26), (4, 26), (5, 21), (6, 10), (7, 1), (8, 19), (9, 2), (10, 14), (11, 1), (13, 3), (15, 2), (16, 3), (18, 1)]): p.append("identifier-lowercase inventory")
 if re.search(r"\bidentifier-lowercase\b",md): p.append("md identifier-lowercase anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-lowercase\n"))
if __name__=="__main__": unittest.main()
