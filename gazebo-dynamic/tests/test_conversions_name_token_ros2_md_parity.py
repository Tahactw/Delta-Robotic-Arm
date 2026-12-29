import io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; names=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NAME]
 if (len(names),len(set(names)),sorted(set(names)))!=(266, 69, ['BELT_GZ_TOPIC', 'BELT_MAX', 'BELT_MIN', 'False', 'JOINT_NAMES', 'MAX_NAME_LEN', 'Q_MAX', 'Q_MIN', 'TORQUE_CAP_NM', 'True', 'TypeError', 'ValueError', 'allow_empty', 'and', 'any', 'append', 'bool', 'by_name', 'c', 'clamp_torque', 'def', 'dict', 'except', 'float', 'for', 'if', 'import', 'in', 'int', 'isfinite', 'isinstance', 'items', 'joint_cmd_vector3d', 'joint_names', 'len', 'list', 'math', 'max', 'min', 'n', 'name', 'names', 'not', 'or', 'ord', 'out', 'phase_cmd', 'positions', 'q0', 'q1', 'q2', 'r', 'raise', 'return', 'sanitize_label', 'sorted', 'str', 'suction_cmd', 'tau', 'text', 'trajectory_point_cmd', 'try', 'tuple', 'v', 'validate_belt_cmd', 'validate_joint_cmd', 'value', 'values', 'zip']): p.append("name-token inventory")
 if re.search(r"\bname-token\b",md): p.append("md name-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz_new=1\n",md))
  self.assertTrue(problems(src,md+"\nname-token\n"))
if __name__=="__main__": unittest.main()
