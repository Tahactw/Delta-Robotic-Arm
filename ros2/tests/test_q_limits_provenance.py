#!/usr/bin/env python3
"""q-limit provenance/consistency tests (Issue #163). Stdlib only."""

import math
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "ros2" / "delta_bridge"))
from delta_bridge import conversions as cv  # noqa: E402


class QLimitsProvenanceTests(unittest.TestCase):
    def test_limits_ordered_finite(self):
        self.assertTrue(math.isfinite(cv.Q_MIN))
        self.assertTrue(math.isfinite(cv.Q_MAX))
        self.assertLess(cv.Q_MIN, cv.Q_MAX)
        self.assertEqual((cv.Q_MIN, cv.Q_MAX), (-0.9, 1.9))

    def test_urdf_matches_conversions(self):
        xacro = (ROOT / "ros2/delta_description/urdf/delta.urdf.xacro").read_text()
        m = re.search(r'<limit lower="([-\d.]+)" upper="([-\d.]+)"', xacro)
        self.assertIsNotNone(m)
        self.assertEqual(float(m.group(1)), cv.Q_MIN)
        self.assertEqual(float(m.group(2)), cv.Q_MAX)

    def test_provenance_marker_everywhere(self):
        for rel in ("ros2/delta_bridge/delta_bridge/conversions.py",
                    "ros2/delta_description/urdf/delta.urdf.xacro"):
            text = (ROOT / rel).read_text()
            self.assertIn("Provenance (#163)", text, rel)
            self.assertIn("PLACEHOLDER", text, rel)
            self.assertIn("-0.83", text, rel)

    def test_boundary_validation(self):
        self.assertEqual(cv.validate_joint_cmd([cv.Q_MIN, 0, cv.Q_MAX]),
                         (cv.Q_MIN, 0.0, cv.Q_MAX))
        for bad in ([cv.Q_MIN - 0.01, 0, 0], [0, 0, cv.Q_MAX + 0.01],
                    [float("nan"), 0, 0], [float("inf"), 0, 0]):
            with self.assertRaises(ValueError):
                cv.validate_joint_cmd(bad)


if __name__ == "__main__":
    unittest.main()
