"""Static exact-pin contract gazebo-dynamic/ros2/README.md (#585)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ros2" / "README.md"
EXPECTED_SIZE = 2510
EXPECTED_SHA256 = "902cff8041f2657de911503739c9ba025cce49ecdb94c92d61de3fb0969f3c2b"
HEADINGS = ['# ros2_control prep (#86)', '', 'Prep stage only — no dynamics/behaviour change, no hardware yet.', '', '- `urdf/delta.urdf.xacro` — 3 motor joints (effort cap 1.40 N·m, mirroring', '  `plugin/DeltaControl.cc`) + suction gpio; `mock_components` plugin for', '  bring-up. TODO: real `DeltaHardwareInterface`.', '- `config/controllers.yaml` — joint_state_broadcaster +', '  joint_trajectory_controller (position command, 200 Hz manager).', '- `launch/delta_control.launch.py` — spawner stub (sim/mock).', '', 'Next stages: gz_ros2_control sim integration, hardware interface over the', 'motor drivers, suction gpio wiring, seed 7+42 gate in ROS2 sim (Dash).', '', '## Dash integration stage-0 (#80)', '', '# ROS2 prep (ROS2-prep r1, issue #80)', '', 'Stage 0 (this PR, after forearm anti-spin + sealed suction):', 'description + config only, validated offline — no ROS2 runtime is', 'claimed until a Jazzy environment runs it.', '', '- `gen_urdf.py` → `urdf/delta_robot.urdf`: generated from the same', '  constants as the Gazebo world (`kinematics.py` Rb/Rp/L1/L2/ZB,', '  gen_world masses, motor limits effort 1.40 / velocity 10.47,', '  damping 0.02 / friction 0.011). URDF is a tree: the parallelogram', '  forearm loop cannot be expressed, so rods/platform are fixed-joint', '  visual/inertial links at home pose; the Gazebo plugin remains the', '  loop-closure authority in sim, exactly as today.', '- `<ros2_control>` in the URDF: effort command + position/velocity/', '  effort state on motor0..2, hardware plugin', '  `gz_ros2_control/GazeboSimSystem` in sim. Sim-to-real = swap only', '  this plugin for the real servo hardware interface; controllers,', '  gains and topics stay.', '- `config/ros2_controllers.yaml`: controller_manager @1000 Hz', '  (1 ms physics), JointStateBroadcaster + JointGroupEffortController,', '  gains = validated plugin PID (kp 8, kd 0.55, ki 1.2, i_clamp 0.03;', '  PD = i 0, see ../PID.md).', '- `config/ros_gz_bridge.yaml`: existing gz seams bridged 1:1', '  (`/delta/joint_cmd`, `/clock`, camera). Suction/phase StringMsg', '  channels stay gz-side until a ROS2 node owns pick logic.', '', 'Next stages (need ROS2 Jazzy + gz_ros2_control installed):', '1. Launch: robot_state_publisher + gz sim + bridge, joint_cmd from a', '   ROS2 node reproducing main.py trajectory timing; seed 7+42 gate.', '2. ros2_control effort controller in the loop replacing plugin PID;', '   same gains, compare track_err/saturation vs PID.md layer 2.', '3. Real hardware interface stub + calibration (home/encoder offsets,', '   backlash, gain retune around sim values, E-stop) — same code path.', '', '— Dash, Team A Leader']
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
