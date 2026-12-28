import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; names=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Name)]
 if (len(names),sorted(set(n.id for n in names)))!=(157, ['BELT_GZ_TOPIC', 'BELT_MAX', 'BELT_MIN', 'JOINT_NAMES', 'MAX_NAME_LEN', 'Q_MAX', 'Q_MIN', 'TORQUE_CAP_NM', 'TypeError', 'ValueError', 'allow_empty', 'any', 'bool', 'by_name', 'c', 'dict', 'float', 'int', 'isinstance', 'items', 'joint_names', 'len', 'list', 'math', 'max', 'min', 'n', 'name', 'names', 'ord', 'out', 'positions', 'q0', 'q1', 'q2', 'sanitize_label', 'sorted', 'str', 'tau', 'text', 'tuple', 'v', 'validate_joint_cmd', 'value', 'values', 'zip']): p.append("name-reference inventory")
 if re.search(r"\bname-reference\b",md): p.append("md name-reference anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz_name\n",md))
  self.assertTrue(problems(src,md+"\nname-reference\n"))
if __name__=="__main__": unittest.main()
