import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]; ann={}
 for n in ast.walk(ast.parse(conv_text)):
  if isinstance(n,ast.FunctionDef): ann[n.name]=ast.unparse(n.returns) if n.returns else None
 if ann!={"validate_joint_cmd":None,"trajectory_point_cmd":None,"sanitize_label":None,"joint_cmd_vector3d":None,"clamp_torque":None,"suction_cmd":None,"phase_cmd":None,"validate_belt_cmd":None}: p.append("return annotation inventory")
 if "->" in md: p.append("md return anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("def clamp_torque(tau):","def clamp_torque(tau) -> float:"),md))
  self.assertTrue(problems(conv,md+"\n-> float\n"))
if __name__=="__main__": unittest.main()
