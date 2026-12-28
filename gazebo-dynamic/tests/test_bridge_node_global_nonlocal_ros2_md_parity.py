import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; names=sorted(set(nm for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.Global,ast.Nonlocal)) for nm in n.names))
 if names!=[]: p.append("global/nonlocal inventory")
 if re.search(r"\bglobal-nonlocal\b",md): p.append("md global-nonlocal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef zz():\n global zz\n",md))
  self.assertTrue(problems(src,md+"\nglobal-nonlocal\n"))
if __name__=="__main__": unittest.main()
