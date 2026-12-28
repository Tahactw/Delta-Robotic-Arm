import io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; strs=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.STRING]
 if (len(strs),len(set(strs)),sorted(set(strs)))!=(18, 18, ['"""Clamp one joint torque to the +-1.40 N*m output-shaft cap.\n\n    Finite values saturate at the cap (matching the plugin hard cap and\n    URDF effort limit); bool/str/NaN/inf raise ValueError -- a non-finite\n    torque must never be silently clamped into a plausible command.\n    """', '"""Map a JointTrajectory point (names + positions) to (q0, q1, q2).\n\n    Names may arrive in any order but must be exactly motor0..2, once\n    each; a partial or duplicated trajectory is rejected whole rather\n    than half-applied to the arm.\n    """', '"""Map a joint command to gz Vector3d fields {\'x\': q0, \'y\': q1, \'z\': q2}.\n\n    The plugin reads /delta/joint_cmd Vector3d as (q0, q1, q2) in x/y/z\n    order (SPEC contract); validation runs first, so an invalid command\n    raises instead of producing a partial message.\n    """', '"""Pure ROS2<->Gazebo bridge conversions for the Delta robot (#85).\n\nNo rclpy / gz imports here: every rule that can reject a bad command is\nunit-testable with the stdlib alone, and bridge_node.py stays a thin\ntransport shell. Same fail-safe class as #58/#67: a non-finite or\nout-of-limit joint command must never reach the plugin, where NaN\nwould poison the integrator.\n"""', '"""ROS2 /delta/phase_cmd -> gz /delta/phase StringMsg data.\n\n    Phase labels are logged to CSV; empty is meaningless, so rejected.\n    """', '"""ROS2 /delta/suction_cmd -> gz /delta/suction StringMsg data.\n\n    Cube model name, or \'\' for release (empty allowed).\n    """', '"""Return (q0, q1, q2) floats, or raise ValueError.\n\n    Accepts any sequence of exactly three finite numbers inside the\n    joint limits. Rejects bools (a bool is an int subclass and almost\n    certainly a wiring bug), strings, NaN/inf and out-of-limit angles.\n    """', '"""Return belt velocity m/s in [-1, 1], or raise ValueError (#146)."""', '"""Validate a suction cube name / phase label for the gz StringMsg.\n\n    The plugin logs phase into CSV and matches suction names against\n    model names, so commas/newlines/control characters are rejected\n    here instead of silently mangled downstream. Empty suction means\n    release, hence allow_empty by default.\n    """', '",\\n\\r"', '"/model/conveyor/link/belt/track_cmd_vel"', '"label must not be empty"', '"motor0"', '"motor1"', '"motor2"', '"x"', '"y"', '"z"']): p.append("string-token inventory")
 if re.search(r"\bstring-token\b",md): p.append("md string-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz='x'\n",md))
  self.assertTrue(problems(src,md+"\nstring-token\n"))
if __name__=="__main__": unittest.main()
