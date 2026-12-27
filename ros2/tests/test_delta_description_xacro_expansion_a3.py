"""delta_description xacro expansion + URDF tree check (delta-ros-ready-A r1).

Local gate (Agent 3, 2026-12-27 Cairo): expanded with the real `xacro`
package (sim:=true and sim:=false, both exit 0) and parsed the result
with yourdfpy as the check_urdf-equivalent parser (urdfdom's check_urdf
binary is not installed in Agent 3's VM; no ROS 2 / Gazebo run claimed).
CI has no xacro installed, so the expansion tests skip there and the
stdlib source contract below is what CI enforces.
"""
import os
import unittest
import xml.etree.ElementTree as ET

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
SRC = os.path.join(ROOT, "ros2/delta_description/urdf/delta.urdf.xacro")

try:
    import xacro
except ImportError:  # CI: stdlib only
    xacro = None


def expand(sim):
    doc = xacro.process_file(SRC, mappings={"sim": sim})
    return ET.fromstring(doc.toprettyxml())


def tree_problems(root):
    p = []
    links = [l.get("name") for l in root.findall("link")]
    if links != ["base_link", "upperarm0", "upperarm1", "upperarm2",
                 "platform", "suction_cup"]:
        p.append("links")
    joints = root.findall("joint")
    children = [j.find("child").get("link") for j in joints]
    if len(children) != len(set(children)):
        p.append("dup-child")
    if [l for l in links if l not in children] != ["base_link"]:
        p.append("root")
    for j in joints:
        if j.find("parent").get("link") not in links:
            p.append("orphan-parent")
        if j.get("type") == "revolute":
            lim = j.find("limit")
            if lim is None or lim.get("effort") != "1.40":
                p.append("effort-cap")
            if (lim.get("lower"), lim.get("upper")) != ("-0.9", "1.9"):
                p.append("q-limits")
    rc = root.find("ros2_control")
    if rc is None or [j.get("name") for j in rc.findall("joint")] != \
            ["motor0", "motor1", "motor2"]:
        p.append("ros2_control-joints")
    return p


class TestSourceContract(unittest.TestCase):
    """Always runs (stdlib): the constructs the expansion relies on."""

    def test_source(self):
        with open(SRC) as f:
            text = f.read()
        for token in ('<xacro:arg name="sim" default="true"/>',
                      '<xacro:macro name="arm" params="i phi">',
                      '<xacro:arm i="0"', '<xacro:arm i="1"',
                      '<xacro:arm i="2"',
                      'effort="1.40"',
                      "gz_ros2_control/GazeboSimSystem",
                      "$(arg hardware_plugin)"):
            self.assertIn(token, text)


@unittest.skipUnless(xacro, "xacro not installed (CI stdlib-only)")
class TestExpansion(unittest.TestCase):
    def test_sim_expansion_clean(self):
        root = expand("true")
        self.assertEqual(tree_problems(root), [])
        self.assertEqual(root.find("ros2_control/hardware/plugin").text,
                         "gz_ros2_control/GazeboSimSystem")

    def test_hw_expansion_clean(self):
        root = expand("false")
        self.assertEqual(tree_problems(root), [])
        self.assertEqual(root.find("ros2_control/hardware/plugin").text,
                         "mock_components/GenericSystem")

    def test_mutation_detected(self):
        root = expand("true")
        root.find("joint/limit").set("effort", "1.50")
        self.assertIn("effort-cap", tree_problems(root))


if __name__ == "__main__":
    unittest.main(verbosity=2)
