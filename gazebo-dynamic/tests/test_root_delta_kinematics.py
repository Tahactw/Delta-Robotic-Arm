"""Tests for root scripts/delta_kinematics.py (#258). Analytic only."""
import math
import os
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "..", "scripts"))
import delta_kinematics as dk  # noqa: E402


class TestHome(unittest.TestCase):
    def test_home_equal_thetas_near_theta_home(self):
        thetas = dk.inverse_kinematics((0.0, 0.0, dk.EFF_HOME_Z))
        self.assertEqual(len(thetas), 3)
        for theta in thetas:
            self.assertAlmostEqual(theta, thetas[0], places=12)
            self.assertAlmostEqual(theta, dk.THETA_HOME, delta=0.01)


class TestRoundTrip(unittest.TestCase):
    POINTS = [(0.04, 0.0, dk.EFF_HOME_Z),
              (0.0, 0.04, dk.EFF_HOME_Z + 0.015),
              (-0.04, -0.02, dk.EFF_HOME_Z - 0.015),
              (0.02, 0.02, 0.09),
              (0.0, 0.0, dk.EFF_HOME_Z)]

    def test_rod_length_closure(self):
        for p in self.POINTS:
            thetas = dk.inverse_kinematics(p)
            for theta, phi in zip(thetas, dk.PHIS):
                elbow = dk.elbow(theta, phi)
                anchor = (p[0] + dk.R_EFF * math.cos(phi),
                          p[1] + dk.R_EFF * math.sin(phi), p[2])
                self.assertAlmostEqual(math.dist(elbow, anchor),
                                       dk.L_FORE, places=9)

    def test_120_degree_rotation_symmetry(self):
        p = (0.03, 0.01, 0.08)
        base = dk.inverse_kinematics(p)
        ang = math.radians(120)
        rotated = (p[0] * math.cos(ang) - p[1] * math.sin(ang),
                   p[0] * math.sin(ang) + p[1] * math.cos(ang), p[2])
        # PHIS are (-60, 60, 180); rotating +120 permutes arms cyclically.
        got = dk.inverse_kinematics(rotated)
        for expected, actual in zip(sorted(base), sorted(got)):
            self.assertAlmostEqual(expected, actual, places=9)

    def test_unreachable_raises(self):
        with self.assertRaises(ValueError):
            dk.inverse_kinematics((0.0, 0.0, 2.0))
        with self.assertRaises(ValueError):
            dk.inverse_kinematics((1.0, 0.0, dk.EFF_HOME_Z))


if __name__ == "__main__":
    unittest.main()
