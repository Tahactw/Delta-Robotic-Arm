import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); counts=[t.string.count('_') for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(counts),max(counts),sum(counts),sorted(collections.Counter(counts).items()))!=(265, 4, 93, [(0, 198), (1, 47), (2, 17), (4, 3)]): p.append("identifier-underscore inventory")
 if re.search(r"\bidentifier-underscore\b",md): p.append("md identifier-underscore anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-underscore\n"))
if __name__=="__main__": unittest.main()
