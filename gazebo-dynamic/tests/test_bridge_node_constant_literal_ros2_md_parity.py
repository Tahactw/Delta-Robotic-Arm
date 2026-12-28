import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; consts=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Constant)]
 inv=(len(consts),sorted(collections.Counter(type(n.value).__name__ for n in consts).items()))
 if inv!=(32, [('NoneType', 1), ('int', 7), ('str', 24)]): p.append("constant-literal inventory")
 if re.search(r"\bconstant-literal\b",md): p.append("md constant-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nconstant-literal\n"))
if __name__=="__main__": unittest.main()
