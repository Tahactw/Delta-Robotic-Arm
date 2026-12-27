import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; kwargs=sorted(set(k.arg for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Call) for k in n.keywords))
 if kwargs!=['action', 'default', 'description', 'encoding', 'errors', 'exist_ok', 'help', 'parents', 'type']: p.append("kwarg inventory")
 if re.search(r"\bkeyword\b",md): p.append("md keyword anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_f(zz=1)\n",md))
  self.assertTrue(problems(src,md+"\nkeyword\n"))
if __name__=="__main__": unittest.main()
