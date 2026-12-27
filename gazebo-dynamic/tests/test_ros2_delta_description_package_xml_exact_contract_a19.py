"""Exact static contract for ros2/delta_description/package.xml (#659).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "delta_description" / "package.xml"


class TestDeltaDescriptionPackageXmlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 932)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "4acbbbc172920b6efcef86492c3c113d444290607c35040515b34c348982351a")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 20)
        self.assertEqual(self.lines[0], '<?xml version="1.0"?>')
        self.assertEqual(self.lines[-1], "</package>")
        root = ET.fromstring(self.data.decode("utf-8"))
        self.assertEqual(root.tag, "package")
        self.assertEqual(root.get("format"), "3")
        self.assertEqual([c.tag for c in root], [
            "name", "version", "description", "maintainer", "license",
            "buildtool_depend", "depend", "depend",
            "exec_depend", "exec_depend", "exec_depend",
            "exec_depend", "exec_depend", "export"])
        self.assertEqual(root.findtext("name"), "delta_description")
        self.assertEqual(root.findtext("version"), "0.1.0")
        self.assertEqual(root.findtext("license"), "Apache-2.0")
        self.assertEqual(root.findtext("buildtool_depend"), "ament_cmake")
        self.assertEqual([d.text for d in root.findall("depend")],
                         ["xacro", "robot_state_publisher"])
        self.assertEqual([d.text for d in root.findall("exec_depend")],
                         ["controller_manager", "gz_ros2_control",
                          "joint_state_broadcaster",
                          "joint_trajectory_controller",
                          "mock_components"])
        self.assertEqual(root.findtext("export/build_type"), "ament_cmake")


if __name__ == "__main__":
    unittest.main()
