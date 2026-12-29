import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); finals=[t.string[-1] for t in toks if t.type==tokenize.NAME and not keyword.iskeyword(t.string)]
 if (len(finals),sorted(collections.Counter(finals).items()))!=(191, [('0', 2), ('1', 2), ('2', 2), ('C', 1), ('M', 3), ('N', 9), ('S', 6), ('X', 6), ('c', 4), ('d', 13), ('e', 24), ('h', 4), ('l', 6), ('n', 6), ('p', 2), ('r', 26), ('s', 17), ('t', 27), ('u', 9), ('v', 16), ('x', 1), ('y', 5)]): p.append("identifier-final inventory")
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
