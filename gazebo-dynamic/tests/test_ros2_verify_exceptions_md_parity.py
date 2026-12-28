import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; types=[n for n in ast.walk(ast.parse(py_text)) if isinstance(n,ast.Raise)]
 if types: p.append("raised set not empty")
 for w in ["ValueError","TypeError","RuntimeError","Exception"]:
  if w in md: p.append("md exception anchor "+w)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py+"\nraise RuntimeError('x')\n",md))
  self.assertTrue(problems(py,md+"\nRuntimeError\n"))
if __name__=="__main__": unittest.main()
