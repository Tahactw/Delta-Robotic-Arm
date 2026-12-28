import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; fns=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef))]
 sigs=sorted((n.name,tuple(a.arg for a in n.args.posonlyargs+n.args.args),tuple(a.arg for a in n.args.kwonlyargs),bool(n.args.vararg),bool(n.args.kwarg)) for n in fns)
 if (len(fns),sigs)!=(8, [('clamp_torque', ('tau',), (), False, False), ('joint_cmd_vector3d', ('values',), (), False, False), ('phase_cmd', ('text',), (), False, False), ('sanitize_label', ('text',), ('allow_empty',), False, False), ('suction_cmd', ('text',), (), False, False), ('trajectory_point_cmd', ('joint_names', 'positions'), (), False, False), ('validate_belt_cmd', ('value',), (), False, False), ('validate_joint_cmd', ('values',), (), False, False)]): p.append("function-signature inventory")
 if re.search(r"\bfunction-signature\b",md): p.append("md function-signature anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef zz(a):\n pass\n",md))
  self.assertTrue(problems(src,md+"\nfunction-signature\n"))
if __name__=="__main__": unittest.main()
