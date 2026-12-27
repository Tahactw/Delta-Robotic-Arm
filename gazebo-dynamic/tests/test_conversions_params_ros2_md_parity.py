import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]; sig={}
 for n in ast.walk(ast.parse(conv_text)):
  if isinstance(n,ast.FunctionDef):
   sig[n.name]=[a.arg for a in n.args.args]+[a.arg for a in n.args.kwonlyargs]
 if sig!={"validate_joint_cmd":["values"],"trajectory_point_cmd":["joint_names","positions"],"sanitize_label":["text","allow_empty"],"joint_cmd_vector3d":["values"],"clamp_torque":["tau"],"suction_cmd":["text"],"phase_cmd":["text"],"validate_belt_cmd":["value"]}: p.append("param inventory")
 for w in ["values","joint_names","positions","allow_empty","tau","value"]:
  if re.search(r"\b"+w+r"\b",md): p.append("md param anchor "+w)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("def clamp_torque(tau)","def clamp_torque(torque)"),md))
  self.assertTrue(problems(conv,md+"\njoint_names\n"))
if __name__=="__main__": unittest.main()
