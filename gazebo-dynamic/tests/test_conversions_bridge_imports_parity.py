import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
EXPECTED={"joint_cmd_vector3d","phase_cmd","suction_cmd","trajectory_point_cmd","validate_joint_cmd","BELT_GZ_TOPIC","sanitize_label","validate_belt_cmd"}
def problems(conv_text,node_text):
 p=[]; defined=set()
 for n in ast.parse(conv_text).body:
  if isinstance(n,(ast.FunctionDef,ast.ClassDef)): defined.add(n.name)
  elif isinstance(n,ast.Assign):
   for t in n.targets:
    if isinstance(t,ast.Name): defined.add(t.id)
    elif isinstance(t,ast.Tuple):
     for e in t.elts: defined.add(e.id)
 imported=set()
 for n in ast.walk(ast.parse(node_text)):
  if isinstance(n,ast.ImportFrom) and n.module=="conversions":
   imported.update(a.name for a in n.names)
 if imported!=EXPECTED: p.append("imported set")
 if not imported<=defined: p.append("missing definitions "+str(imported-defined))
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(NODE).read()),[])
 def test_mutations(self):
  conv,node=open(CONV).read(),open(NODE).read()
  self.assertTrue(problems(conv.replace("def suction_cmd","def suction_command"),node))
  self.assertTrue(problems(conv,node.replace("validate_belt_cmd","validate_belt_command")))
if __name__=="__main__": unittest.main()
