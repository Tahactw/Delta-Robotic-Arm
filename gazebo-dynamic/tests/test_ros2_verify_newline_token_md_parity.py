import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]
 nl=[repr(t.string) for t in toks if t.type==tokenize.NEWLINE]; nlt=[repr(t.string) for t in toks if t.type==tokenize.NL]
 if (len(nl),sorted(collections.Counter(nl).items()),len(nlt),sorted(collections.Counter(nlt).items()))!=(124, [("'\\n'", 124)], 30, [("'\\n'", 30)]): p.append("newline-token inventory")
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
