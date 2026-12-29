import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); vals=[sum(1 for ch in t.string.lower() if ch.isalpha() and ch not in "aeiou") for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(vals),max(vals),sum(vals),sorted(collections.Counter(vals).items()))!=(265, 13, 1099, [(0, 10), (1, 23), (2, 38), (3, 71), (4, 21), (5, 44), (6, 14), (7, 13), (8, 9), (9, 2), (10, 8), (11, 9), (13, 3)]): p.append("identifier-consonant inventory")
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
