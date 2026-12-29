import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); initials=[t.string[0] for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(initials),sorted(collections.Counter(initials).items()))!=(265, [('B', 7), ('D', 5), ('F', 4), ('G', 2), ('J', 2), ('N', 3), ('S', 8), ('V', 8), ('_', 6), ('a', 8), ('b', 2), ('c', 8), ('d', 12), ('e', 10), ('f', 4), ('g', 19), ('i', 2), ('j', 3), ('m', 40), ('n', 4), ('o', 12), ('p', 20), ('q', 2), ('r', 5), ('s', 48), ('t', 5), ('v', 6), ('w', 7), ('x', 1), ('y', 1), ('z', 1)]): p.append("identifier-initial inventory")
 if re.search(r"\bidentifier-initial\b",md): p.append("md identifier-initial anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-initial\n"))
if __name__=="__main__": unittest.main()
