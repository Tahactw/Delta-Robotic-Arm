"""Static contract: gazebo-dynamic delta.urdf.xacro XML (#583). No xacro."""
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "ros2" / "urdf" / "delta.urdf.xacro"
XACRO = "{http://www.ros.org/wiki/xacro}"


def check(text):
    errors = []
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        return [f"XML: {exc}"]
    if root.tag != "robot" or root.get("name") != "delta":
        errors.append(f"root {root.tag} name {root.get('name')}")
    links = [el.get("name") for el in root.iter("link")]
    if links != ["base_link", "${name}_link", "effector_link"]:
        errors.append(f"links {links}")
    macros = [el.get("name") for el in root.iter(f"{XACRO}macro")]
    if macros != ["motor", "motor_iface"]:
        errors.append(f"macros {macros}")
    motors = [el.get("name") for el in root.iter(f"{XACRO}motor")]
    if motors != ["motor_0", "motor_1", "motor_2"]:
        errors.append(f"motors {motors}")
    ifaces = [el.get("name") for el in root.iter(f"{XACRO}motor_iface")]
    if ifaces != ["motor_0", "motor_1", "motor_2"]:
        errors.append(f"motor_ifaces {ifaces}")
    names = links + macros + motors
    plain = [n for n in names if n and "${" not in n]
    if len(plain) != len(set(plain)):
        errors.append("duplicate names")
    for anchor in ['lower="-0.35"', 'upper="1.45"', 'effort="1.40"',
                   'velocity="10.47"', 'damping="0.02"', 'friction="0.011"',
                   "mock_components/GenericSystem"]:
        if anchor not in text:
            errors.append(f"anchor {anchor} missing")
    declared = set(re.findall(r'xacro:macro name="(\w+)"', text))
    used = set(re.findall(r"<xacro:(\w+)", text)) - {"macro"}
    if not used <= declared:
        errors.append(f"undeclared xacro macros {used - declared}")
    return errors


class TestDeltaUrdfXacroContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace('effort="1.40"', 'effort="1.41"')))
        self.assertTrue(check(self.text.replace('name="motor_2"', 'name="motor_1"', 1)))


if __name__ == "__main__":
    unittest.main()
