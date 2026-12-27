"""License declaration inventory (#872).

Pins the exact current declarations so drift is explicit. NOTE the
divergence, named here for leader visibility: root LICENSE is MIT
while both ROS2 package.xml files declare Apache-2.0. They currently
differ; this test does NOT assert they are equal and edits nothing.
"""
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class LicenseInventory(unittest.TestCase):
    def test_root_license_is_mit(self):
        text = (ROOT / "LICENSE").read_text(encoding="utf-8")
        self.assertIn("MIT License", text)
        self.assertIn("Copyright (c) 2026 Taha Mohammed Naser", text)
        self.assertIn('THE SOFTWARE IS PROVIDED "AS IS"', text)

    def test_ros2_packages_declare_apache_2_0(self):
        for pkg in ("delta_bridge", "delta_description"):
            path = ROOT / "ros2" / pkg / "package.xml"
            root = ET.parse(path).getroot()
            self.assertEqual(root.findtext("name"), pkg)
            self.assertEqual(root.findtext("license"), "Apache-2.0")
            self.assertIn("<license>Apache-2.0</license>",
                          path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
