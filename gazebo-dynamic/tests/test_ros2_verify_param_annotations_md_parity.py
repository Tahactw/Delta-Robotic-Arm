import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def ann(text):
 out={}
 for n in ast.walk(ast.parse(text)):
  if isinstance(n,ast.FunctionDef): out[n.name]={a.arg:(ast.unparse(a.annotation) if a.annotation else None) for a in n.args.posonlyargs+n.args.args+n.args.kwonlyargs}
 return out
def problems(py_text,md):
 p=[]
 if ann(py_text)!={"read":{"root":"Path","rel":"str"},"check":{"root":"Path"},"self_test":{"root":"Path"},"main":{}}: p.append("param annotation inventory")
 # Divergence: annotations exist, no param-type anchors in MD.
 if "root:" in md or "rel:" in md: p.append("md param-type anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("def read(root: Path, rel: str)","def read(root: str, rel: str)"),md))
  self.assertTrue(problems(py,md+"\nroot: Path\n"))
if __name__=="__main__": unittest.main()
