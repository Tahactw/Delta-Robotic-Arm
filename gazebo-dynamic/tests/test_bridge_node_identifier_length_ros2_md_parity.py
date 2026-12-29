import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); lens=[len(t.string) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(lens),max(lens),sum(lens),sorted(collections.Counter(lens).items()))!=(265, 20, 1727, [(1, 33), (2, 11), (3, 16), (4, 68), (5, 8), (6, 18), (7, 22), (8, 14), (9, 17), (10, 16), (11, 11), (12, 4), (13, 5), (14, 1), (15, 3), (17, 4), (18, 5), (19, 6), (20, 3)]): p.append("identifier-length inventory")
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
