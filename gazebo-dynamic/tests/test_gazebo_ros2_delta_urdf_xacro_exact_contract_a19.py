"""Exact static contract for gazebo ros2 delta.urdf.xacro (#683).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, no xacro expansion.
"""
import hashlib
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ros2" / "urdf" / "delta.urdf.xacro"


class TestDeltaUrdfXacroExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.lines = cls.txt.splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 2206)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "c314ee9c30899eb3f80b5614a346b15d730b1c6e7f16b63a0aba3a6db14aff13")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 47)
        self.assertEqual(self.lines[0], '<?xml version="1.0"?>')
        self.assertEqual(self.lines[-1], "</robot>")
        self.assertIn('<robot xmlns:xacro="http://www.ros.org/wiki/xacro" '
                      'name="delta">', self.txt)
        for token in ('<link name="base_link"/>',
                      '<link name="effector_link"/>',
                      '<xacro:macro name="motor" params="name axis">',
                      '<limit lower="-0.35" upper="1.45" effort="1.40" '
                      'velocity="10.47"/>',
                      '<dynamics damping="0.02" friction="0.011"/>',
                      '<joint name="suction" type="fixed">',
                      '<ros2_control name="DeltaSystem" type="system">',
                      '<plugin>mock_components/GenericSystem</plugin>',
                      '<xacro:macro name="motor_iface" params="name">',
                      '<gpio name="suction">',
                      '<command_interface name="enable"/>',
                      '<state_interface name="holding"/>'):
            self.assertIn(token, self.txt)
        axes = re.findall(r'<xacro:motor name="motor_\d" axis="([^"]+)"/>',
                          self.txt)
        self.assertEqual(axes, ["-1 0 0", "0.5 -0.866025 0",
                                "0.5 0.866025 0"])
        ifaces = re.findall(r'<xacro:motor_iface name="(motor_\d)"/>',
                            self.txt)
        self.assertEqual(ifaces, ["motor_0", "motor_1", "motor_2"])


if __name__ == "__main__":
    unittest.main()
