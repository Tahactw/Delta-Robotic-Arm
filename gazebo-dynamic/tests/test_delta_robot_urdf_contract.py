"""Static contract for gazebo-dynamic/ros2/urdf/delta_robot.urdf (#417).

Read-only XML parsing only (stdlib); nothing is imported or executed
from the target, and the URDF itself is not edited here.
"""
import unittest
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
URDF = ROOT / "gazebo-dynamic" / "ros2" / "urdf" / "delta_robot.urdf"

MOTORS = {"motor0", "motor1", "motor2"}
EFFORT_LIMIT = "1.40"  # SPEC.md output-shaft torque cap, N·m
UPPER_LENGTH = "0.1299"
ROD_LENGTH = "0.3157"


def cylinder_length(link):
    cyl = link.find("./visual/geometry/cylinder")
    return cyl.get("length") if cyl is not None else None


def errors(text):
    try:
        robot = ET.fromstring(text)
    except ET.ParseError as exc:
        return [f"XML not well-formed: {exc}"]
    errs = []
    if robot.tag != "robot" or robot.get("name") != "delta_robot":
        errs.append(f"robot name {robot.get('name')!r} != 'delta_robot'")
    links = robot.findall("link")
    link_names = [link.get("name") for link in links]
    for name, count in Counter(link_names).items():
        if count != 1:
            errs.append(f"link {name!r} defined {count} times")
    link_set = set(link_names)
    revolute = {}
    for joint in robot.findall("joint"):
        for end in ("parent", "child"):
            node = joint.find(end)
            if node is not None and node.get("link") not in link_set:
                errs.append(
                    f"joint {joint.get('name')!r} {end} link "
                    f"{node.get('link')!r} is not a defined link"
                )
        if joint.get("type") == "revolute":
            revolute[joint.get("name")] = joint
    if set(revolute) != MOTORS:
        errs.append(f"revolute joints {sorted(revolute)} != {sorted(MOTORS)}")
    for name, joint in revolute.items():
        limit = joint.find("limit")
        effort = limit.get("effort") if limit is not None else None
        if effort != EFFORT_LIMIT:
            errs.append(f"{name} effort limit {effort!r} != {EFFORT_LIMIT!r}")
    for link in links:
        name = link.get("name") or ""
        if name.startswith("upper"):
            if cylinder_length(link) != UPPER_LENGTH:
                errs.append(
                    f"{name} cylinder length {cylinder_length(link)!r} "
                    f"!= {UPPER_LENGTH!r}"
                )
        elif name.startswith("rod"):
            if cylinder_length(link) != ROD_LENGTH:
                errs.append(
                    f"{name} cylinder length {cylinder_length(link)!r} "
                    f"!= {ROD_LENGTH!r}"
                )
    return errs


class DeltaRobotUrdfContract(unittest.TestCase):
    def setUp(self):
        self.text = URDF.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        # Effort limit raised above the 1.40 cap.
        self.assertTrue(errors(
            self.text.replace('effort="1.40"', 'effort="1.50"', 1)))
        # A joint child renamed to a link that does not exist.
        self.assertTrue(errors(
            self.text.replace('<child link="upper0"/>',
                              '<child link="upper9"/>', 1)))
        # motor2 dropped from the revolute set.
        self.assertTrue(errors(
            self.text.replace('<joint name="motor2" type="revolute">',
                              '<joint name="motor2" type="fixed">', 1)))
        # Upper-arm / rod lengths drift.
        self.assertTrue(errors(
            self.text.replace('length="0.1299"', 'length="0.1300"', 1)))
        self.assertTrue(errors(
            self.text.replace('length="0.3157"', 'length="0.3158"', 1)))


if __name__ == "__main__":
    unittest.main()
