import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def ann(text):
 out={}
 for n in ast.walk(ast.parse(text)):
  if isinstance(n,ast.FunctionDef): out[n.name]={a.arg:(ast.unparse(a.annotation) if a.annotation else None) for a in n.args.posonlyargs+n.args.args+n.args.kwonlyargs}
 return out
def problems(conv_text,md):
 p=[]
 if ann(conv_text)!={"validate_joint_cmd":{"values":None},"trajectory_point_cmd":{"joint_names":None,"positions":None},"sanitize_label":{"text":None,"allow_empty":None},"joint_cmd_vector3d":{"values":None},"clamp_torque":{"tau":None},"suction_cmd":{"text":None},"phase_cmd":{"text":None},"validate_belt_cmd":{"value":None}}: p.append("param annotation inventory")
 if "tau:" in md: p.append("md param-type anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("def clamp_torque(tau):","def clamp_torque(tau: float):"),md))
  self.assertTrue(problems(conv,md+"\ntau: float\n"))
if __name__=="__main__": unittest.main()
