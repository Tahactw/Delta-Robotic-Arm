import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); finals=[t.string[-1] for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(finals),sorted(collections.Counter(finals).items()))!=(367, [('D', 11), ('E', 4), ('H', 5), ('S', 4), ('_', 7), ('b', 2), ('c', 2), ('d', 40), ('e', 34), ('f', 4), ('g', 8), ('h', 23), ('k', 20), ('l', 26), ('n', 12), ('o', 1), ('p', 6), ('r', 27), ('s', 71), ('t', 57), ('x', 1), ('y', 2)]): p.append("identifier-final inventory")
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
