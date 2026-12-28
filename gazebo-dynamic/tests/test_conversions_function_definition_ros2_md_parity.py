import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; fns=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef))]
 if (len(fns),sorted(n.name for n in fns))!=(8, ['clamp_torque', 'joint_cmd_vector3d', 'phase_cmd', 'sanitize_label', 'suction_cmd', 'trajectory_point_cmd', 'validate_belt_cmd', 'validate_joint_cmd']): p.append("function-definition inventory")
 if re.search(r"\bfunction-definition\b",md): p.append("md function-definition anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef zz():\n pass\n",md))
  self.assertTrue(problems(src,md+"\nfunction-definition\n"))
if __name__=="__main__": unittest.main()
