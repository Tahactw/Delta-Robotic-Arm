"""Dual delta.urdf.xacro torque-cap parity + limit divergence (#874).

XML/text only; xacro is never executed. The limit divergence between
the two files is pinned exactly, not harmonized.
"""
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DESC = ROOT / "ros2" / "delta_description" / "urdf" / "delta.urdf.xacro"
GD = ROOT / "gazebo-dynamic" / "ros2" / "urdf" / "delta.urdf.xacro"


def limits(path):
    root = ET.parse(path).getroot()
    return root, [e.attrib for e in root.iter("limit")]


class DualXacroParity(unittest.TestCase):
    def test_both_robot_delta_and_torque_cap_1_40(self):
        for path in (DESC, GD):
            root, lims = limits(path)
            self.assertEqual(root.get("name"), "delta")
            self.assertTrue(lims)
            for lim in lims:
                self.assertEqual(lim["effort"], "1.40")

    def test_delta_description_limits_and_placeholder(self):
        _, lims = limits(DESC)
        self.assertEqual(lims, [{"lower": "-0.9", "upper": "1.9",
                                 "effort": "1.40", "velocity": "8.0"}])
        text = DESC.read_text(encoding="utf-8")
        self.assertIn("PLACEHOLDER", text)
        self.assertIn("SDF motor", text)
        self.assertIn("limits are narrower (-0.35..1.45)", text)

    def test_gazebo_dynamic_limits_and_motor_axes(self):
        _, lims = limits(GD)
        self.assertEqual(lims, [{"lower": "-0.35", "upper": "1.45",
                                 "effort": "1.40", "velocity": "10.47"}])
        text = GD.read_text(encoding="utf-8")
        self.assertIn("PHIS 90/210/330 deg", text)
        axes = re.findall(r'<xacro:motor name="motor_\d" axis="([^"]+)"/>',
                          text)
        self.assertEqual(axes, ["-1 0 0", "0.5 -0.866025 0",
                                "0.5 0.866025 0"])


if __name__ == "__main__":
    unittest.main()
