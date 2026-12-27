import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; flags=[]
 for n in ast.walk(ast.parse(py_text)):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=="add_argument":
   flags.extend(a.value for a in n.args if isinstance(a,ast.Constant) and str(a.value).startswith("--"))
 if flags!=["--root","--self-test"]: p.append("argparse flags")
 md_flags=sorted(set(re.findall(r"--[a-z][a-z-]*",md)))
 if md_flags!=["--self-test"]: p.append("md flag anchors")
 # Divergence: --root exists in code, undocumented in ROS2_VERIFY.md.
 if "--root" in md: p.append("root documented divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace('"--root"','"--repo"'),md))
  self.assertTrue(problems(py,md+"\n--root\n"))
if __name__=="__main__": unittest.main()
