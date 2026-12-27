import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_PATH=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; vals={}
 for n in ast.parse(py_text).body:
  if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id in ("EXPECTED_SUBSCRIBE",):
   vals[n.targets[0].id]={e.value for e in n.value.elts}
 if vals.get("EXPECTED_SUBSCRIBE")!={"/delta/joint_cmd","/delta/suction","/delta/phase"}: p.append("subscribe set")
 if 'EXPECTED_PUBLISH = EXPECTED_SUBSCRIBE | {"/model/conveyor/link/belt/track_cmd_vel"}' not in py_text: p.append("publish set")
 table=set(re.findall(r"^\| `(/[^`]+)` \|",md,re.M))
 if table!={"/delta/joint_cmd","/delta/suction","/delta/phase","/model/conveyor/link/belt/track_cmd_vel"}: p.append("md topic table")
 if "`scripts/ros2_verify.py`" not in md: p.append("md script ref")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY_PATH).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY_PATH).read(),open(MD).read()
  self.assertTrue(problems(py.replace('"/delta/phase"','"/delta/stage"'),md))
  self.assertTrue(problems(py,md.replace("| `/delta/suction` |","| `/delta/grip` |")))
if __name__=="__main__": unittest.main()
