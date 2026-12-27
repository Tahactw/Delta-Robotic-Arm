import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]
 funcs=[n.name for n in ast.parse(conv_text).body if isinstance(n,ast.FunctionDef)]
 if funcs!=["validate_joint_cmd","trajectory_point_cmd","sanitize_label","joint_cmd_vector3d","clamp_torque","suction_cmd","phase_cmd","validate_belt_cmd"]: p.append("function inventory")
 # Divergence: no conversion function name is anchored in ROS2.md.
 named=[f for f in funcs if f in md]
 if named: p.append("function anchors divergence "+",".join(named))
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("def clamp_torque","def clamp_torques"),md))
  self.assertTrue(problems(conv,md+"\nvalidate_joint_cmd\n"))
if __name__=="__main__": unittest.main()
