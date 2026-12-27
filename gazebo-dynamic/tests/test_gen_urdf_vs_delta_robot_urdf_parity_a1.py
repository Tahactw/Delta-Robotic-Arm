"""Cross-file parity pin (#905, Agent 1).

Static only: AST-parse gazebo-dynamic/ros2/gen_urdf.py and XML-parse
gazebo-dynamic/ros2/urdf/delta_robot.urdf. Never import or execute
the generator. Pins current link/joint numeric agreement exactly.
"""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GEN = ROOT / "gazebo-dynamic/ros2/gen_urdf.py"
URDF = ROOT / "gazebo-dynamic/ros2/urdf/delta_robot.urdf"


class GenUrdfParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = GEN.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.src)
        cls.robot = ET.parse(URDF).getroot()
        cls.links = {e.get("name"): e for e in cls.robot.findall("link")}
        cls.joints = {e.get("name"): e for e in cls.robot.findall("joint")}

    def test_generator_imports_geometry_not_literals(self):
        imports = [n for n in ast.walk(self.tree)
                   if isinstance(n, ast.ImportFrom) and n.module == "kinematics"]
        self.assertEqual(len(imports), 1)
        self.assertEqual([a.name for a in imports[0].names],
                         ["Rb", "Rp", "L1", "L2", "ZB", "PHIS"])
        # Upper-arm / rod cylinder lengths come from L1 / L2 names.
        self.assertIn("cyl(0.009, L1,", self.src)
        self.assertIn("cyl(0.0035, L2,", self.src)
        self.assertIn('effort="1.40"', self.src)
        self.assertIn('xyz="0 0 0.3539"', self.src)

    def test_link_inventory_and_inertials(self):
        self.assertEqual(sorted(self.links),
                         ["base_link", "platform"]
                         + [f"rod{i}_{j}" for i in range(3) for j in range(2)]
                         + [f"upper{i}" for i in range(3)])
        expected = {  # name prefix -> (mass, ixx, cyl radius, cyl length)
            "base_link": (5.0, 0.05, 0.105, 0.024),
            "upper": (0.112, 0.0008, 0.009, 0.1299),   # length == L1
            "rod": (0.019, 0.00016, 0.0035, 0.3157),   # length == L2
            "platform": (0.055, 4e-05, 0.045, 0.012),
        }
        for name, link in self.links.items():
            key = next(k for k in expected if name.startswith(k))
            mass, ixx, radius, length = expected[key]
            self.assertEqual(float(link.find("inertial/mass").get("value")), mass, name)
            inertia = link.find("inertial/inertia")
            for attr in ("ixx", "iyy", "izz"):
                self.assertEqual(float(inertia.get(attr)), ixx, (name, attr))
            for attr in ("ixy", "ixz", "iyz"):
                self.assertEqual(float(inertia.get(attr)), 0.0, (name, attr))
            cyl = link.find("visual/geometry/cylinder")
            self.assertEqual(float(cyl.get("radius")), radius, name)
            self.assertEqual(float(cyl.get("length")), length, name)

    def test_motor_joints(self):
        origins = {"motor0": "0.00000 0.07465 0.62",
                   "motor1": "-0.06465 -0.03733 0.62",
                   "motor2": "0.06465 -0.03733 0.62"}
        axes = {"motor0": "-1.00000 0.00000 0",
                "motor1": "0.50000 -0.86603 0",
                "motor2": "0.50000 0.86603 0"}
        for i in range(3):
            joint = self.joints[f"motor{i}"]
            self.assertEqual(joint.get("type"), "revolute")
            self.assertEqual(joint.find("parent").get("link"), "base_link")
            self.assertEqual(joint.find("child").get("link"), f"upper{i}")
            self.assertEqual(joint.find("origin").get("xyz"), origins[f"motor{i}"])
            self.assertEqual(joint.find("axis").get("xyz"), axes[f"motor{i}"])
            limit = joint.find("limit")
            self.assertEqual(
                {k: float(limit.get(k))
                 for k in ("lower", "upper", "effort", "velocity")},
                {"lower": -0.35, "upper": 1.45, "effort": 1.40, "velocity": 10.47})
            dyn = joint.find("dynamics")
            self.assertEqual(float(dyn.get("damping")), 0.02)
            self.assertEqual(float(dyn.get("friction")), 0.011)

    def test_fixed_joints_and_ros2_control(self):
        for i in range(3):
            for j in range(2):
                joint = self.joints[f"rod{i}_{j}_fixed"]
                self.assertEqual(joint.get("type"), "fixed")
                self.assertEqual(joint.find("parent").get("link"), f"upper{i}")
                self.assertEqual(joint.find("child").get("link"), f"rod{i}_{j}")
                self.assertEqual(joint.find("origin").get("xyz"), "0 0 0")
        platform = self.joints["platform_fixed"]
        self.assertEqual(platform.find("origin").get("xyz"), "0 0 0.3539")
        control = self.robot.find("ros2_control")
        self.assertEqual(control.get("name"), "DeltaSystem")
        self.assertEqual(control.find("hardware/plugin").text,
                         "gz_ros2_control/GazeboSimSystem")
        cjoints = control.findall("joint")
        self.assertEqual([j.get("name") for j in cjoints],
                         ["motor0", "motor1", "motor2"])
        for joint in cjoints:
            self.assertEqual(
                [e.get("name") for e in joint.findall("command_interface")],
                ["effort"])
            self.assertEqual(
                [e.get("name") for e in joint.findall("state_interface")],
                ["position", "velocity", "effort"])


if __name__ == "__main__":
    unittest.main()
