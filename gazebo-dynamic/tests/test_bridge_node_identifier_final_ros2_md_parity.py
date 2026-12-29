import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); finals=[t.string[-1] for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(finals),sorted(collections.Counter(finals).items()))!=(265, [('0', 4), ('2', 4), ('3', 1), ('4', 2), ('C', 2), ('_', 3), ('a', 10), ('d', 19), ('e', 34), ('f', 40), ('g', 31), ('h', 5), ('l', 4), ('m', 18), ('n', 17), ('o', 1), ('p', 4), ('q', 7), ('r', 14), ('s', 15), ('t', 5), ('x', 1), ('y', 12), ('z', 12)]): p.append("identifier-final inventory")
 if re.search(r"\bidentifier-final\b",md): p.append("md identifier-final anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-final\n"))
if __name__=="__main__": unittest.main()
