import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); initials=[t.string[0] for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(initials),sorted(collections.Counter(initials).items()))!=(367, [('A', 1), ('E', 9), ('J', 1), ('O', 1), ('P', 9), ('R', 15), ('T', 1), ('_', 7), ('a', 31), ('b', 8), ('c', 12), ('d', 8), ('e', 34), ('f', 8), ('g', 1), ('h', 2), ('i', 4), ('j', 3), ('l', 10), ('m', 10), ('n', 7), ('o', 9), ('p', 31), ('r', 58), ('s', 52), ('t', 14), ('u', 1), ('w', 20)]): p.append("identifier-initial inventory")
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
