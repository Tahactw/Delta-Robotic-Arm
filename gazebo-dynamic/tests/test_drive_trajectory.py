"""Tests for root scripts/drive.py trajectory (#259). Analytic only.

Imports drive (which imports delta_kinematics); Publisher/gz code is
never constructed or run.
"""
import math
import os
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "..", "scripts"))
import drive  # noqa: E402


class TestTrajectory(unittest.TestCase):
    def samples(self):
        n = int(drive.DURATION * drive.RATE)
        return [(i / drive.RATE, drive.joint_commands(i / drive.RATE))
                for i in range(n + 1)]

    def test_starts_ends_home_finite(self):
        series = self.samples()
        self.assertEqual(len(series), 361)  # 12 s at 30 Hz inclusive
        for _, cmds in (series[0], series[-1]):
            for cmd in cmds:
                self.assertAlmostEqual(cmd, drive.THETA0, places=12)
        for _, cmds in series:
            self.assertEqual(len(cmds), 3)
            self.assertTrue(all(math.isfinite(c) for c in cmds))

    def test_bounded_joint_rates(self):
        series = self.samples()
        max_rate = 0.0
        for (_, a), (_, b) in zip(series, series[1:]):
            max_rate = max(max_rate, max(abs(x - y) for x, y in zip(a, b))
                           * drive.RATE)
        self.assertLess(max_rate, 1.0)  # rad/s; observed ~0.61

    def test_smoothstep_c1_endpoints(self):
        eps = 1e-6
        for x0 in (0.0, 1.0):
            slope = (drive._smoothstep(x0 + eps)
                     - drive._smoothstep(x0 - eps)) / (2 * eps)
            self.assertAlmostEqual(slope, 0.0, delta=1e-4)
        self.assertEqual(drive._smoothstep(-1.0), 0.0)
        self.assertEqual(drive._smoothstep(2.0), 1.0)
        self.assertAlmostEqual(drive._smoothstep(0.5), 0.5)

    def test_loop_radius_bob_envelope(self):
        for i in range(361):
            x, y, z = drive.target(i / drive.RATE)
            self.assertLessEqual(math.hypot(x, y), 0.040 + 1e-9)
            self.assertLessEqual(abs(z - drive.HOME[2]), 0.015 + 1e-9)


if __name__ == "__main__":
    unittest.main()
