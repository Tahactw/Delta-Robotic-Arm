import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; ops=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.OP]
 if (len(ops),sorted(collections.Counter(ops).items()))!=(539, [('!=', 3), ('(', 99), (')', 99), ('+', 1), ('+=', 3), (',', 68), ('->', 4), ('.', 60), ('/', 9), (':', 42), ('=', 48), ('==', 2), ('[', 27), (']', 27), ('{', 23), ('|', 1), ('}', 23)]): p.append("operator-token inventory")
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
