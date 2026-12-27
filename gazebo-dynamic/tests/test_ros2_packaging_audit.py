"""ROS2 packaging audit gaps pinned (delta-ros-ready-A r2)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def errors(audit, pkg, bridge):
    errs = []
    for anchor in ["gz.transport13", "ros2/delta_bridge/package.xml",
                   "delta_control.launch.py", "setup.cfg",
                   "GazeboSimSystem", "Apache-2.0"]:
        if anchor not in audit:
            errs.append(f"audit missing {anchor}")
    if "gz.transport13" not in bridge:
        errs.append("bridge_node lost gz.transport13; update audit")
    if any(d.startswith("gz") for d in pkg.split("<depend>")[1:]):
        errs.append("package.xml gained gz depend; update audit gap 1")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.a = (GD / "ROS2_PACKAGING_AUDIT.md").read_text()
        self.p = (ROOT / "ros2/delta_bridge/package.xml").read_text()
        self.b = (ROOT / "ros2/delta_bridge/delta_bridge/bridge_node.py").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.a, self.p, self.b), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.a, self.p + "<depend>gz</depend>", self.b))


if __name__ == "__main__":
    unittest.main()
