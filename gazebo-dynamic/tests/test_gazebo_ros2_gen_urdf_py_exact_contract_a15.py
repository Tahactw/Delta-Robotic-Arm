"""Static exact-pin contract gazebo-dynamic/ros2/gen_urdf.py (#679)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ros2" / "gen_urdf.py"
EXPECTED_SIZE = 4239
EXPECTED_SHA256 = "9e854b8b7b760a02cf37ca43b00a670490c665217a3e2a3683335c4c9cd22b43"
HEADINGS = ['"""Generate delta_robot.urdf from the same constants as the Gazebo', 'world (scripts/kinematics.py + gen_world.py masses). ROS2-prep r1', '(#80): URDF is the ros2_control / robot_state_publisher description;', 'the closed-loop forearms stay in the Gazebo plugin (URDF trees cannot', 'express the parallelogram loop), so rods/platform are visual+inertial', 'links on fixed joints at home pose, documented in ros2/README.md.', 'Run: python3 ros2/gen_urdf.py  (writes ros2/urdf/delta_robot.urdf)', 'Check: python3 ros2/gen_urdf.py --check  (drift gate, #216; no write)', '"""', 'import math, os, sys', 'sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))', 'from kinematics import Rb, Rp, L1, L2, ZB, PHIS  # noqa: E402', '', 'def link(name, mass, ixx, visual):', '    return (f\'  <link name="{name}">\\n\'', '            f\'    <inertial><mass value="{mass}"/>\'', '            f\'<inertia ixx="{ixx}" ixy="0" ixz="0" iyy="{ixx}" \'', '            f\'iyz="0" izz="{ixx}"/></inertial>\\n{visual}  </link>\\n\')', '', 'def cyl(r, l, rgba):', '    return (f\'    <visual><geometry><cylinder radius="{r}" \'', '            f\'length="{l}"/></geometry><material name="m">\'', '            f\'<color rgba="{rgba}"/></material></visual>\\n\')', '', 'def render():', '    out = [\'<?xml version="1.0"?>\\n<robot name="delta_robot">\\n\']', '    out.append(link("base_link", 5.0, 0.05, cyl(0.105, 0.024, "0.95 0.75 0.05 1")))', '    for i, phi in enumerate(PHIS):', '        u = (math.cos(phi), math.sin(phi))', '        t = (-math.sin(phi), math.cos(phi))', '        sx, sy = Rb * u[0], Rb * u[1]', '        out.append(link(f"upper{i}", 0.112, 8e-4, cyl(0.009, L1, "0.85 0.85 0.87 1")))', '        out.append(', '            f\'  <joint name="motor{i}" type="revolute">\\n\'', '            f\'    <parent link="base_link"/><child link="upper{i}"/>\\n\'', '            f\'    <origin xyz="{sx:.5f} {sy:.5f} {ZB}" rpy="0 0 0"/>\\n\'', '            f\'    <axis xyz="{t[0]:.5f} {t[1]:.5f} 0"/>\\n\'', '            f\'    <limit lower="-0.35" upper="1.45" effort="1.40" \'', '            f\'velocity="10.47"/>\\n\'', '            f\'    <dynamics damping="0.02" friction="0.011"/>\\n  </joint>\\n\')', '        for j in range(2):', '            out.append(link(f"rod{i}_{j}", 0.019, 1.6e-4,', '                            cyl(0.0035, L2, "0.85 0.85 0.87 1")))', '            out.append(', '                f\'  <joint name="rod{i}_{j}_fixed" type="fixed">\\n\'', '                f\'    <parent link="upper{i}"/><child link="rod{i}_{j}"/>\\n\'', '                f\'    <origin xyz="0 0 0" rpy="0 0 0"/>\\n  </joint>\\n\')', '    out.append(link("platform", 0.055, 4e-5, cyl(0.045, 0.012, "0.95 0.75 0.05 1")))', '    out.append(\'  <joint name="platform_fixed" type="fixed">\\n\'', '               \'    <parent link="base_link"/><child link="platform"/>\\n\'', '               \'    <origin xyz="0 0 0.3539" rpy="0 0 0"/>\\n  </joint>\\n\')', '    # ros2_control: same interface sim (gz_ros2_control) and real', '    # hardware swap; gains mirror plugin PID kp=8 kd=0.55 ki=1.2.', '    out.append(\'  <ros2_control name="DeltaSystem" type="system">\\n\'', "               '    <hardware><plugin>gz_ros2_control/GazeboSimSystem'", "               '</plugin></hardware>\\n')", '    for i in range(3):', '        out.append(f\'    <joint name="motor{i}">\\n\'', '                   \'      <command_interface name="effort"/>\\n\'', '                   \'      <state_interface name="position"/>\\n\'', '                   \'      <state_interface name="velocity"/>\\n\'', '                   \'      <state_interface name="effort"/>\\n\'', "                   '    </joint>\\n')", "    out.append('  </ros2_control>\\n</robot>\\n')", '    return "".join(out)', '', 'def urdf_path():', '    return os.path.join(os.path.dirname(__file__), "urdf", "delta_robot.urdf")', '', 'def check(path=None):', '    """True iff committed URDF equals render() (#216 drift gate)."""', '    path = path or urdf_path()', '    try:', '        with open(path) as f:', '            return f.read() == render()', '    except OSError:', '        return False', '', 'def main(argv=None):', '    argv = sys.argv[1:] if argv is None else argv', '    if "--check" in argv:', '        ok = check()', '        print("gen_urdf --check:", "OK" if ok else "DRIFT vs committed delta_robot.urdf")', '        return 0 if ok else 1', '    path = urdf_path()', '    with open(path, "w") as f:', '        f.write(render())', '    print("wrote", path)', '    return 0', '', 'if __name__ == "__main__":', '    sys.exit(main())']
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
