import io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]
 ind=[len(t.string) for t in toks if t.type==tokenize.INDENT]; ded=sum(1 for t in toks if t.type==tokenize.DEDENT)
 if (len(ind),ind,ded)!=(24, [4, 8, 12, 12, 12, 16, 16, 12, 16, 16, 16, 12, 16, 16, 12, 16, 16, 12, 12, 16, 16, 8, 8, 4], 24): p.append("indent-token inventory")
 if re.search(r"\bindent-token\b",md): p.append("md indent-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nif True:\n    pass\n",md))
  self.assertTrue(problems(src,md+"\nindent-token\n"))
if __name__=="__main__": unittest.main()
