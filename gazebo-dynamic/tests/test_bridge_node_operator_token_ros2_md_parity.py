import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; ops=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.OP]
 if (len(ops),sorted(collections.Counter(ops).items()))!=(334, [('(', 67), (')', 67), (',', 46), ('.', 86), (':', 24), (';', 3), ('=', 20), ('==', 1), ('[', 4), (']', 4), ('{', 6), ('}', 6)]): p.append("operator-token inventory")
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
