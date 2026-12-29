import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]
 nl=[repr(t.string) for t in toks if t.type==tokenize.NEWLINE]; nlt=[repr(t.string) for t in toks if t.type==tokenize.NL]
 if (len(nl),sorted(collections.Counter(nl).items()),len(nlt),sorted(collections.Counter(nlt).items()))!=(79, [("'\\n'", 79)], 21, [("'\\n'", 21)]): p.append("newline-token inventory")
 if re.search(r"\bnewline-token\b",md): p.append("md newline-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nnewline-token\n"))
if __name__=="__main__": unittest.main()
