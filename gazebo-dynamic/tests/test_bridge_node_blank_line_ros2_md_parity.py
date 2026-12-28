import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]
 if sum(1 for l in src_text.splitlines() if l.strip()=="")!=14: p.append("blank-line inventory")
 if re.search(r"\bblank-line\b",md): p.append("md blank-line anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n\n",md))
  self.assertTrue(problems(src,md+"\nblank-line\n"))
if __name__=="__main__": unittest.main()
