"""gazebo-dynamic/ROS2.md referenced paths existence (#1169).

Existing vs planned/absent referenced paths pinned separately:
config/controllers.yaml, launch/, urdf/ are referenced as planned
structure and do not exist yet.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {"../ros2/README.md", "/", "config/controllers.yaml",
              "gazebo-dynamic/", "gazebo-dynamic/ros2/",
              "launch/delta_control.launch.py", "plugin/DeltaControl.cc",
              "ros2/", "ros2/README.md", "ros2/tests/", "scripts/",
              "urdf/delta.urdf.xacro"}
EXISTING_GD = {"plugin/DeltaControl.cc", "ros2/", "ros2/README.md", "scripts/"}
PLANNED_GD = {"config/controllers.yaml", "launch/delta_control.launch.py",
              "urdf/delta.urdf.xacro", "ros2/tests/"}


def referenced(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and "\n" not in t
            and ":" not in t and "*" not in t}


def errors(text, exists_gd, exists_root):
    errs = []
    if referenced(text) != REFERENCED:
        errs.append(f"ROS2.md referenced paths drifted: {sorted(referenced(text))}")
    for rel in EXISTING_GD:
        if not exists_gd(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    for rel in PLANNED_GD:
        if exists_gd(rel):
            errs.append(f"planned path now exists: {rel}; update pin deliberately")
    if not exists_root("gazebo-dynamic/ros2"):
        errs.append("gazebo-dynamic/ros2 missing at root")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "ROS2.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists(),
                                lambda p: (ROOT / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("plugin/DeltaControl.cc", "plugin/Delta.cc"),
                               lambda p: (GD / p).exists(),
                               lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
