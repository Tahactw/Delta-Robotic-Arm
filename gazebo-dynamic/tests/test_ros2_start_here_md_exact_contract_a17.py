"""Exact static contract test (#1702, Agent 17). Bytes/text only."""
import hashlib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'ros2/START_HERE.md'
SIZE = 5350
SHA256 = 'eabdc194c72dae408845f41bc626458c8ed482c1501d0f76c52d4e2657bf065e'
LINES = 74
FIRST = '# ROS 2 — Start Here (Delta Robotic Arm)'
PENULTIMATE = ''
LAST = '- Legacy `gazebo-dynamic/ros2/` duplicates root `ros2/` (URDF, controllers, bridge) with a `/delta/joint_cmd` type conflict and URDF limit/velocity divergence. Canonical: root tree. Cleanup only via labelled tickets with Dash other-leader review. Reported, not fixed here.'


class ExactContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = SOURCE.read_bytes()
        cls.lines = cls.raw.decode("utf-8").splitlines()

    def test_exact_size_and_sha256(self):
        self.assertEqual(len(self.raw), SIZE)
        self.assertEqual(hashlib.sha256(self.raw).hexdigest(), SHA256)

    def test_lines_and_edges(self):
        self.assertEqual(len(self.lines), LINES)
        self.assertEqual(self.lines[0], FIRST)
        self.assertEqual(self.lines[-2], PENULTIMATE)
        self.assertEqual(self.lines[-1], LAST)


if __name__ == "__main__":
    unittest.main()
