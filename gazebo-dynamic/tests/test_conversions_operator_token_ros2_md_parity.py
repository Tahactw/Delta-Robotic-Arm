import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; ops=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.OP]
 if (len(ops),sorted(collections.Counter(ops).items()))!=(277, [('!', 9), ('!=', 2), ('(', 61), (')', 61), ('*', 1), (',', 30), ('-', 3), ('.', 4), (':', 28), ('<', 1), ('<=', 4), ('=', 17), ('==', 1), ('>', 1), ('[', 3), (']', 3), ('{', 24), ('}', 24)]): p.append("operator-token inventory")
 if re.search(r"\boperator-token\b",md): p.append("md operator-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1+2\n",md))
  self.assertTrue(problems(src,md+"\noperator-token\n"))
if __name__=="__main__": unittest.main()
