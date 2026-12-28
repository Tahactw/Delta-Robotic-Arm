import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; assigns=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Assign)]
 if (len(assigns),sorted(ast.unparse(t) for n in assigns for t in n.targets))!=(18, ['(m.x, m.y, m.z)', 'fields', 'gz', 'm', 'm', 'm', 'm', 'm', 'm.data', 'm.data', 'm.data', 'm.data', 'node', 'self.pub_belt', 'self.pub_estop', 'self.pub_phase', 'self.pub_q', 'self.pub_suction']): p.append("plain-assignment inventory")
 if re.search(r"\bplain-assignment\b",md): p.append("md plain-assignment anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nplain-assignment\n"))
if __name__=="__main__": unittest.main()
