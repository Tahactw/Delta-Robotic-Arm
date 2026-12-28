import io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; names=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NAME]
 if (len(names),len(set(names)),sorted(set(names)))!=(319, 86, ['BELT_GZ_TOPIC', 'Bool', 'Boolean', 'DeltaBridge', 'Double', 'Float64', 'Float64MultiArray', 'GzNode', 'JointTrajectory', 'Node', 'None', 'String', 'StringMsg', 'ValueError', 'Vector3d', '__init__', '__name__', '_send_q', 'advertise', 'args', 'as', 'bool', 'boolean_pb2', 'class', 'conversions', 'create_subscription', 'data', 'def', 'destroy_node', 'double_pb2', 'e', 'except', 'fields', 'finally', 'from', 'get_logger', 'gz', 'if', 'import', 'info', 'init', 'joint_cmd_vector3d', 'joint_names', 'm', 'main', 'msg', 'msgs10', 'node', 'not', 'on_belt', 'on_estop', 'on_joint_cmd', 'on_phase', 'on_suction', 'on_trajectory', 'phase_cmd', 'points', 'positions', 'pub_belt', 'pub_estop', 'pub_phase', 'pub_q', 'pub_suction', 'publish', 'q', 'rclpy', 'return', 'sanitize_label', 'self', 'shutdown', 'spin', 'std_msgs', 'stringmsg_pb2', 'suction_cmd', 'super', 'trajectory_msgs', 'trajectory_point_cmd', 'transport13', 'try', 'validate_belt_cmd', 'validate_joint_cmd', 'vector3d_pb2', 'warning', 'x', 'y', 'z']): p.append("name-token inventory")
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
