import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; ann={}
 for n in ast.walk(ast.parse(py_text)):
  if isinstance(n,ast.FunctionDef): ann[n.name]=ast.unparse(n.returns) if n.returns else None
 if ann!={"read":"str","check":"tuple[list[str], list[str]]","self_test":"int","main":"int"}: p.append("return annotation inventory")
 # Divergence: annotations exist, no return-arrow anchors in MD.
 if "->" in md: p.append("md return anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("def main() -> int:","def main() -> None:"),md))
  self.assertTrue(problems(py,md+"\n-> int\n"))
if __name__=="__main__": unittest.main()
