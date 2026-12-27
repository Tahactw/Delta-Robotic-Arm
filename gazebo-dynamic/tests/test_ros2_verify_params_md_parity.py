import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; sig={}
 for n in ast.walk(ast.parse(py_text)):
  if isinstance(n,ast.FunctionDef):
   sig[n.name]=[a.arg for a in n.args.args]+[a.arg for a in n.args.kwonlyargs]
 if sig!={"read":["root","rel"],"check":["root"],"self_test":["root"],"main":[]}: p.append("param inventory")
 for w in ["root","rel"]:
  if re.search(r"\b"+w+r"\b",md): p.append("md param anchor "+w)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("def read(root: Path, rel: str)","def read(root: Path, path: str)"),md))
  self.assertTrue(problems(py,md+"\nroot\n"))
if __name__=="__main__": unittest.main()
