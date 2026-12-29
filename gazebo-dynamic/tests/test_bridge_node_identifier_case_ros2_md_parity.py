import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def cat(s):
 if s.startswith('_'): return 'leading_underscore'
 if s.isupper(): return 'upper'
 if s.islower(): return 'lower'
 return 'mixed'
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); cats=[cat(t.string) for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(cats),sorted(collections.Counter(cats).items()))!=(265, [('leading_underscore', 6), ('lower', 220), ('mixed', 37), ('upper', 2)]): p.append("identifier-case inventory")
 if re.search(r"\bidentifier-case\b",md): p.append("md identifier-case anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-case\n"))
if __name__=="__main__": unittest.main()
