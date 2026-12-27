"""delta-ros-ready-A r3: delta_description runtime dependencies.

Every plugin/controller package referenced by the shipped artifacts must
be declared in package.xml, otherwise a clean ROS 2 workspace installs
delta_description but fails at launch/plugin load:
- urdf/delta.urdf.xacro: gz_ros2_control/GazeboSimSystem (sim) and the
  mock_components/GenericSystem hardware_plugin default (hw).
- config/controllers.yaml: controller_manager node plus
  joint_state_broadcaster/JointStateBroadcaster and
  joint_trajectory_controller/JointTrajectoryController types.
Offline only: xacro expansion runs when the xacro package is importable
(CI installs none, so that check skips explicitly there); no ROS 2,
colcon, Gazebo or check_urdf run is claimed.
"""
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "delta_description"
PKG = ROOT / "package.xml"
XACRO = ROOT / "urdf" / "delta.urdf.xacro"
CONTROLLERS = ROOT / "config" / "controllers.yaml"


def declared():
    pkg = ET.parse(PKG).getroot()
    deps = {}
    for tag in ("depend", "exec_depend", "buildtool_depend"):
        deps[tag] = {d.text.strip() for d in pkg.findall(tag)}
    return deps


def referenced():
    """Plugin/controller package prefixes named by shipped artifacts."""
    src = XACRO.read_text()
    plugins = set(re.findall(r"<plugin>([A-Za-z0-9_]+)/", src))
    plugins |= set(re.findall(
        r'name="hardware_plugin" default="([A-Za-z0-9_]+)/', src))
    cfg = CONTROLLERS.read_text()
    controllers = set(re.findall(r"type:\s*([A-Za-z0-9_]+)/", cfg))
    roots = set(re.findall(r"^([A-Za-z0-9_]+):\s*$", cfg, re.M))
    return plugins, controllers, roots


class TestDeltaDescriptionDependencies(unittest.TestCase):
    def test_xacro_plugins_declared(self):
        plugins, _, _ = referenced()
        self.assertEqual(plugins, {"gz_ros2_control", "mock_components"})
        deps = declared()
        for name in plugins:
            self.assertIn(name, deps["exec_depend"],
                          f"{name} plugin referenced but not exec_depend")

    def test_controller_types_declared(self):
        _, controllers, roots = referenced()
        self.assertEqual(controllers, {"joint_state_broadcaster",
                                       "joint_trajectory_controller"})
        self.assertIn("controller_manager", roots)
        deps = declared()
        for name in controllers | {"controller_manager"}:
            self.assertIn(name, deps["exec_depend"],
                          f"{name} referenced by controllers.yaml but "
                          "not exec_depend")

    def test_no_undeclared_or_stale_runtime_deps(self):
        plugins, controllers, _ = referenced()
        deps = declared()
        self.assertEqual(deps["exec_depend"],
                         plugins | controllers | {"controller_manager"})
        self.assertEqual(deps["depend"],
                         {"xacro", "robot_state_publisher"})
        self.assertEqual(deps["buildtool_depend"], {"ament_cmake"})

    def test_offline_xacro_expansion_plugins_declared(self):
        try:
            import xacro
        except ImportError:
            self.skipTest("xacro package not installed (offline CI)")
        deps = declared()
        for sim, plugin in [("true", "gz_ros2_control/GazeboSimSystem"),
                            ("false", "mock_components/GenericSystem")]:
            doc = xacro.process_file(str(XACRO),
                                     mappings={"sim": sim})
            robot = ET.fromstring(doc.toprettyxml())
            self.assertEqual(robot.get("name"), "delta")
            found = [e.text.strip() for e in robot.iter("plugin")]
            self.assertEqual(found, [plugin])
            self.assertIn(plugin.split("/")[0], deps["exec_depend"])
            efforts = {j.find("limit").get("effort")
                       for j in robot.iter("joint")
                       if j.find("limit") is not None}
            self.assertEqual(efforts, {"1.40"})  # torque cap N.m


if __name__ == "__main__":
    unittest.main()
