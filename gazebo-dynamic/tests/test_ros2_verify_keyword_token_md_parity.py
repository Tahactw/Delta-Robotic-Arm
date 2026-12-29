import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; kws=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NAME and keyword.iskeyword(t.string)]
 if (len(kws),sorted(collections.Counter(kws).items()))!=(105, [('True', 4), ('and', 2), ('as', 2), ('continue', 1), ('def', 4), ('else', 9), ('except', 1), ('for', 8), ('from', 2), ('if', 26), ('import', 8), ('in', 17), ('not', 7), ('or', 4), ('return', 8), ('try', 1), ('with', 1)]): p.append("keyword-token inventory")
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
