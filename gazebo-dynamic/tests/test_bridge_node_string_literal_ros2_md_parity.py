import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; strs=[n.value for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Constant) and isinstance(n.value,str)]
 if (len(strs),sorted(strs))!=(24, ['/delta/belt_cmd_vel', '/delta/estop', '/delta/estop', '/delta/joint_cmd', '/delta/joint_cmd', '/delta/phase', '/delta/phase_cmd', '/delta/suction', '/delta/suction_cmd', '/delta/trajectory', "ROS2 -> Gazebo transport bridge node for the Delta robot (#85).\n\nThin shell only: all validation lives in conversions.py (stdlib,\nunit-tested). Topics:\n  ROS2 in : /delta/joint_cmd    std_msgs/Float64MultiArray [q0,q1,q2]\n            /delta/trajectory   trajectory_msgs/JointTrajectory\n                                (first point applied; streaming is a\n                                later stage, stated plainly)\n            /delta/suction_cmd  std_msgs/String (cube model name, ''=release)\n            /delta/phase_cmd    std_msgs/String (log phase label)\n            /delta/estop        std_msgs/Bool (latched e-stop, #153)\n            /delta/belt_cmd_vel std_msgs/Float64 m/s in [-1, 1] (#146)\n  gz out  : /delta/joint_cmd    gz.msgs.Vector3d   (DeltaControl plugin)\n            /delta/suction      gz.msgs.StringMsg\n            /delta/phase        gz.msgs.StringMsg\n            /delta/estop        gz.msgs.Boolean\n            /model/conveyor/link/belt/track_cmd_vel  gz.msgs.Double\nInvalid commands are dropped with a warning, never forwarded.\nRequires ROS2 Jazzy + Gazebo Harmonic (gz.transport13 / gz.msgs10);\nimports are deferred so conversions/tests run without either stack.\n", '__main__', 'delta_bridge', 'delta_bridge up: ROS2 -> gz /delta/*', 'dropped belt_cmd_vel: ', 'dropped empty trajectory', 'dropped joint_cmd: ', 'dropped phase_cmd: ', 'dropped suction_cmd: ', 'dropped trajectory: ', 'estop=', 'x', 'y', 'z']): p.append("string-literal inventory")
 if re.search(r"\bstring-literal\b",md): p.append("md string-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz='x'\n",md))
  self.assertTrue(problems(src,md+"\nstring-literal\n"))
if __name__=="__main__": unittest.main()
