import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; kws=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NAME and keyword.iskeyword(t.string)]
 if (len(kws),sorted(collections.Counter(kws).items()))!=(75, [('False', 1), ('True', 2), ('and', 1), ('def', 8), ('except', 1), ('for', 3), ('if', 14), ('import', 1), ('in', 4), ('not', 11), ('or', 5), ('raise', 15), ('return', 8), ('try', 1)]): p.append("keyword-token inventory")
 if re.search(r"\bkeyword-token\b",md): p.append("md keyword-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nif True: pass\n",md))
  self.assertTrue(problems(src,md+"\nkeyword-token\n"))
if __name__=="__main__": unittest.main()
