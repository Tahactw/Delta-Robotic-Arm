import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
EXPECTED=["EXPECTED_SUBSCRIBE","EXPECTED_PUBLISH","ROS2_ARTIFACT_NAMES","ROS2_ARTIFACT_SUFFIXES","REQUIRED"]
def consts(text):
 out=[]
 for n in ast.parse(text).body:
  if isinstance(n,ast.Assign):
   for t in n.targets:
    if isinstance(t,ast.Name): out.append(t.id)
    elif isinstance(t,ast.Tuple): out+=[e.id for e in t.elts if isinstance(e,ast.Name)]
  elif isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name): out.append(n.target.id)
 return out
def problems(py_text,md):
 p=[]
 if consts(py_text)!=EXPECTED: p.append("constant inventory")
 anchored=[c for c in EXPECTED if re.search(r"\b"+c+r"\b",md)]
 if anchored: p.append("md constant anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("REQUIRED = [","EXTRA = 1\nREQUIRED = ["),md))
  self.assertTrue(problems(py,md+"\nREQUIRED\n"))
if __name__=="__main__": unittest.main()
