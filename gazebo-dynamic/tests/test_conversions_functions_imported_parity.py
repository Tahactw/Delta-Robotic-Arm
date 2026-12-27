import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
def problems(conv_text,node_text):
 p=[]
 funcs=[n.name for n in ast.parse(conv_text).body if isinstance(n,ast.FunctionDef)]
 if funcs!=["validate_joint_cmd","trajectory_point_cmd","sanitize_label","joint_cmd_vector3d","clamp_torque","suction_cmd","phase_cmd","validate_belt_cmd"]: p.append("function inventory")
 imported=[]
 for n in ast.walk(ast.parse(node_text)):
  if isinstance(n,ast.ImportFrom) and n.module=="conversions":
   imported.extend(a.name for a in n.names)
 if sorted(set(imported))!=["BELT_GZ_TOPIC","joint_cmd_vector3d","phase_cmd","sanitize_label","suction_cmd","trajectory_point_cmd","validate_belt_cmd","validate_joint_cmd"]: p.append("imported set")
 # Divergence: clamp_torque defined, never imported by bridge_node.
 if set(funcs)-set(imported)!={"clamp_torque"}: p.append("unimported divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(NODE).read()),[])
 def test_mutations(self):
  conv,node=open(CONV).read(),open(NODE).read()
  self.assertTrue(problems(conv.replace("def clamp_torque","def clamp_torques"),node))
  self.assertTrue(problems(conv,node.replace("sanitize_label","sanitize_labels")))
if __name__=="__main__": unittest.main()
