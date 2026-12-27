import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; args={}
 for n in ast.walk(ast.parse(py_text)):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=="add_argument":
   flag=n.args[0].value
   args[flag]={k.arg:ast.unparse(k.value) for k in n.keywords}
 if args.get("--root",{}).get("default")!="Path(__file__).resolve().parents[2]": p.append("root default")
 if args.get("--root",{}).get("help")!="'repo root (default: two levels above this script)'": p.append("root help")
 if args.get("--self-test")!={"action":"'store_true'","help":"'run mutation tests on a temp copy'"}: p.append("self-test implicit default")
 if re.search(r"default",md,re.I): p.append("md default anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("parents[2]","parents[1]"),md))
  self.assertTrue(problems(py,md+"\ndefault\n"))
if __name__=="__main__": unittest.main()
