import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; names=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Name)]
 if (len(names),sorted(set(n.id for n in names)))!=(116, ['BELT_GZ_TOPIC', 'Bool', 'Boolean', 'DeltaBridge', 'Double', 'Float64', 'Float64MultiArray', 'GzNode', 'JointTrajectory', 'Node', 'String', 'StringMsg', 'ValueError', 'Vector3d', '__name__', 'args', 'bool', 'e', 'fields', 'gz', 'joint_cmd_vector3d', 'm', 'main', 'msg', 'node', 'phase_cmd', 'q', 'rclpy', 'self', 'suction_cmd', 'super', 'trajectory_point_cmd', 'validate_belt_cmd', 'validate_joint_cmd']): p.append("name-reference inventory")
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
