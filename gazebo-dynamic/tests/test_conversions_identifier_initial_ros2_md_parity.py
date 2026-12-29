import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); initials=[t.string[0] for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(initials),sorted(collections.Counter(initials).items()))!=(191, [('B', 7), ('J', 6), ('M', 3), ('Q', 6), ('T', 4), ('V', 15), ('a', 6), ('b', 5), ('c', 5), ('d', 1), ('f', 6), ('i', 17), ('j', 3), ('l', 5), ('m', 6), ('n', 10), ('o', 5), ('p', 3), ('q', 6), ('r', 9), ('s', 7), ('t', 23), ('v', 31), ('z', 2)]): p.append("identifier-initial inventory")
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
