import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[len(t.string.split("_")) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(265, 5, 358, [(1, 198), (2, 47), (3, 17), (5, 3)]): p.append("identifier-segment inventory")
 if re.search(r"\bidentifier-segment\b",md): p.append("md identifier-segment anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nz_z=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-segment\n"))
if __name__=="__main__": unittest.main()
