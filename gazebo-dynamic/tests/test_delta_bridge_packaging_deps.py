"""delta_bridge packaging/deps offline contract (delta-ros-ready-A r2).

Static only: AST/XML/text, no ROS/Gazebo import or runtime claim.
Jazzy/Harmonic build itself requires the stack (not on this VM).
"""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "ros2" / "delta_bridge"


class DeltaBridgePackaging(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pkg = ET.parse(PKG / "package.xml").getroot()
        cls.setup = (PKG / "setup.py").read_text(encoding="utf-8")
        cls.node = (PKG / "delta_bridge" / "bridge_node.py").read_text(
            encoding="utf-8")
        cls.conv = (PKG / "delta_bridge" / "conversions.py").read_text(
            encoding="utf-8")

    def test_package_xml_exact(self):
        self.assertEqual(self.pkg.get("format"), "3")
        self.assertEqual(self.pkg.findtext("name"), "delta_bridge")
        self.assertEqual(self.pkg.findtext("version"), "0.1.0")
        self.assertEqual(self.pkg.findtext("license"), "Apache-2.0")
        self.assertEqual(self.pkg.findtext("buildtool_depend"),
                         "ament_python")
        deps = {d.text for d in self.pkg.findall("depend")}
        self.assertEqual(deps,
                         {"rclpy", "std_msgs", "trajectory_msgs"})
        self.assertEqual(
            self.pkg.findtext("export/build_type"), "ament_python")

    def test_setup_py_parity(self):
        self.assertIn('name="delta_bridge"', self.setup)
        self.assertIn('version="0.1.0"', self.setup)
        self.assertIn('license="Apache-2.0"', self.setup)
        self.assertIn(
            '"bridge_node = delta_bridge.bridge_node:main"',
            self.setup)
        self.assertIn('"resource/delta_bridge"', self.setup)
        self.assertTrue((PKG / "resource" / "delta_bridge").exists())

    def test_imports_vs_deps(self):
        # Declared deps cover the ROS imports in bridge_node.
        for mod in ("import rclpy", "from std_msgs.msg import",
                    "from trajectory_msgs.msg import"):
            self.assertIn(mod, self.node)
        # Harmonic gz deps declared as exec_depend system libraries
        # (r3 fix); imports remain deferred in bridge_node.
        exec_deps = {d.text for d in self.pkg.findall("exec_depend")}
        self.assertEqual(exec_deps, {"launch", "launch_ros",
                                     "gz-msgs10", "gz-transport13",
                                     "ros_gz_bridge", "geometry_msgs",
                                     "sensor_msgs", "rosgraph_msgs"})
        for mod in ("gz.msgs10", "gz.transport13"):
            self.assertIn(mod, self.node)
        self.assertIn("Jazzy", self.node)
        self.assertIn("Harmonic", self.node)

    def test_launch_file(self):
        launch = PKG / "launch" / "bridge.launch.py"
        self.assertTrue(launch.exists())
        src = launch.read_text(encoding="utf-8")
        self.assertIn('package="delta_bridge"', src)
        self.assertIn('executable="bridge_node"', src)
        self.assertIn("launch/bridge.launch.py", self.setup)

    def test_conversions_stdlib_only(self):
        tree = ast.parse(self.conv)
        mods = set()
        for n in tree.body:
            if isinstance(n, ast.Import):
                mods.update(a.name.split(".")[0] for a in n.names)
            if isinstance(n, ast.ImportFrom) and n.module:
                mods.add(n.module.split(".")[0])
        self.assertEqual(mods, {"math"})


if __name__ == "__main__":
    unittest.main()
