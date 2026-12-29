import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string if ch.islower()) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(265, 18, 1527, [(0, 2), (1, 33), (2, 11), (3, 21), (4, 76), (5, 15), (6, 14), (7, 24), (8, 13), (9, 21), (10, 7), (11, 4), (12, 4), (13, 3), (14, 1), (15, 4), (16, 3), (18, 9)]): p.append("identifier-lowercase inventory")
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
