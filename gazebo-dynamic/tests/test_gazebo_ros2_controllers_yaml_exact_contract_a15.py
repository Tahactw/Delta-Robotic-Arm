"""Static exact-pin contract gazebo-dynamic/ros2/config/controllers.yaml (#677)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ros2" / "config" / "controllers.yaml"
EXPECTED_SIZE = 713
EXPECTED_SHA256 = "3cd6cf351b08925b447ed85f3393e9f6be66be5fa2f6c4cd425dcbafc1d8ad06"
HEADINGS = ['# ros2_control prep (#86) — controller layout, not yet wired to hardware.', 'controller_manager:', '  ros__parameters:', '    update_rate: 200  # Hz; matches 50 ms command steps x4 substeps in sim', '    joint_state_broadcaster:', '      type: joint_state_broadcaster/JointStateBroadcaster', '    delta_trajectory_controller:', '      type: joint_trajectory_controller/JointTrajectoryController', 'delta_trajectory_controller:', '  ros__parameters:', '    joints: [motor0, motor1, motor2]', '    command_interfaces: [position]', '    state_interfaces: [position, velocity]', '    state_publish_rate: 100.0', '    action_monitor_rate: 20.0', '    allow_partial_joints_goal: false', '    constraints:', '      stopped_velocity_tolerance: 0.01', '      goal_time: 0.5']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
