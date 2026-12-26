#!/usr/bin/env python3
"""Tests for ``gazebo-dynamic/scripts/kinematics.py``.

Run with either unittest (no extra dependency beyond NumPy, which the
production module already requires) or pytest:

    python3 -m unittest discover -s gazebo-dynamic/tests -v
    python3 -m pytest gazebo-dynamic/tests/test_kinematics.py -v
    python3 gazebo-dynamic/tests/test_kinematics.py

Expected values are not only snapshots: centre-axis angles are derived
analytically in the test, and every sampled point is checked against the
independent geometric invariants of a delta robot (upper-arm length,
forearm length, elbow reconstruction from the returned angle, and the
elbow lying in its arm's radial/vertical plane).
"""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

import numpy as np

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from kinematics import L1, L2, PHIS, ZB, ik  # noqa: E402
from kinematics import Rb as RB  # noqa: E402
from kinematics import Rp as RP  # noqa: E402

# Motor joint limits written into the SDF by scripts/gen_world.py.
# ik() itself is pure geometry and does not enforce these; see
# test_ik_does_not_enforce_sdf_joint_limits below.
JOINT_LIMIT_LOWER = -0.35
JOINT_LIMIT_UPPER = 1.45

# Representative reachable points: both HOME definitions used in the repo
# (gen_world.py z=0.3539, main.py z=0.34), the examples in
# kinematics.py's __main__, and pick/place-height points.
REACHABLE_POINTS = [
    (0.0, 0.0, 0.3539),
    (0.0, 0.0, 0.34),
    (0.0, 0.0, 0.32),
    (0.0, 0.0, 0.25),
    (0.08, 0.0, 0.28),
    (-0.08, 0.05, 0.25),
    (0.16, 0.0, 0.262),
    (-0.19, 0.0, 0.34),
    (0.05, -0.06, 0.30),
]


def radial_unit(phi: float) -> np.ndarray:
    return np.array([math.cos(phi), math.sin(phi), 0.0])


def tangential_unit(phi: float) -> np.ndarray:
    return np.array([-math.sin(phi), math.cos(phi), 0.0])


def shoulder(phi: float) -> np.ndarray:
    return RB * radial_unit(phi) + np.array([0.0, 0.0, ZB])


def platform_anchor(point: np.ndarray, phi: float) -> np.ndarray:
    return point + RP * radial_unit(phi)


def elbow_from_angle(q: float, phi: float) -> np.ndarray:
    """Reconstruct an elbow from a joint angle, per the ik() docstring:
    q=0 is the upper arm horizontal pointing radially out, positive q
    moves the elbow down."""
    return shoulder(phi) + L1 * (
        math.cos(q) * radial_unit(phi) - math.sin(q) * np.array([0.0, 0.0, 1.0])
    )


def analytic_centre_angle(z: float) -> float:
    """Independently solve the centre-axis case.

    On the axis every arm sees the same planar problem: radial offset
    du = RP - RB, vertical offset dz = z - ZB, no tangential offset.
    The elbow direction e=(a, -b) in the (radial, vertical) plane obeys
    |e| = 1 and e . (du, dz) = c with
    c = (L1^2 + du^2 + dz^2 - L2^2) / (2 L1); ik() picks the solution
    with the larger radial component a, and q = atan2(b, a).
    """
    du = RP - RB
    dz = z - ZB
    r2 = du * du + dz * dz
    c = (L1 * L1 + r2 - L2 * L2) / (2.0 * L1)
    h = math.sqrt(r2 - c * c)
    candidates = []
    for sign in (1.0, -1.0):
        a = c * du / r2 + sign * h * (-dz) / r2
        neg_b = c * dz / r2 + sign * h * du / r2
        candidates.append((a, -neg_b))
    a, b = max(candidates, key=lambda ab: ab[0])
    return math.atan2(b, a)



def forward_kinematics(q) -> np.ndarray:
    """Independent FK: platform centre from joint angles alone.

    Each forearm constrains the centre p by |p - C_i| = L2 with
    C_i = elbow_i - RP*u_i. Trilateration: subtract pairs of sphere
    equations for two linear equations, then solve the quadratic
    along their null direction; the platform is the lower-z root
    (the mirror root sits above the elbows).
    """
    centres = np.array(
        [
            elbow_from_angle(float(q[i]), float(PHIS[i]))
            - RP * radial_unit(float(PHIS[i]))
            for i in range(3)
        ]
    )
    rows = 2.0 * (centres[1:] - centres[0])
    rhs = np.sum(centres[1:] ** 2, axis=1) - np.sum(centres[0] ** 2)
    particular, *_ = np.linalg.lstsq(rows, rhs, rcond=None)
    normal = np.cross(rows[0], rows[1])
    normal = normal / np.linalg.norm(normal)
    offset = particular - centres[0]
    along = float(offset @ normal)
    discriminant = L2**2 - float(offset @ offset) + along**2
    if discriminant < -1e-12:
        raise ValueError("no platform pose for these joint angles")
    root = math.sqrt(max(discriminant, 0.0))
    candidates = [
        particular + (-along + root) * normal,
        particular + (-along - root) * normal,
    ]
    return min(candidates, key=lambda point: point[2])


class TestConstants(unittest.TestCase):
    def test_geometry_constants_are_sane(self) -> None:
        self.assertGreater(RB, RP)
        self.assertGreater(L2, L1)
        self.assertGreater(L1, 0.0)
        self.assertGreater(ZB, 0.0)

    def test_arm_azimuths_are_120_degrees_apart(self) -> None:
        self.assertEqual(len(PHIS), 3)
        diffs = np.diff(np.sort(PHIS))
        np.testing.assert_allclose(diffs, [2.0 * math.pi / 3.0] * 2, atol=1e-12)


class TestKnownPoints(unittest.TestCase):
    def test_centre_axis_angles_match_analytic_solution(self) -> None:
        for z in (0.25, 0.28, 0.32, 0.34, 0.3539, 0.38):
            with self.subTest(z=z):
                q, _elbows = ik((0.0, 0.0, z))
                expected = analytic_centre_angle(z)
                np.testing.assert_allclose(q, [expected] * 3, atol=1e-12)

    def test_centre_axis_known_degree_values(self) -> None:
        # Independently evaluated from analytic_centre_angle above.
        known = {
            0.3539: -0.0068437,  # gen_world HOME: upper arms ~horizontal
            0.34: 5.9390256,  # main.py HOME
            0.32: 14.0138145,
            0.25: 41.3417365,
        }
        for z, expected_deg in known.items():
            with self.subTest(z=z):
                q, _elbows = ik((0.0, 0.0, z))
                np.testing.assert_allclose(
                    np.rad2deg(q), [expected_deg] * 3, atol=1e-6
                )

    def test_off_centre_known_degree_values(self) -> None:
        # The example points from kinematics.py's __main__ block; the
        # geometric invariant tests below independently back these up.
        known = {
            (0.08, 0.0, 0.28): [34.0097758, 47.7749165, 18.5092049],
            (-0.08, 0.05, 0.25): [37.5147979, 38.7655388, 64.8060538],
        }
        for point, expected_deg in known.items():
            with self.subTest(point=point):
                q, _elbows = ik(point)
                np.testing.assert_allclose(np.rad2deg(q), expected_deg, atol=1e-6)

    def test_centre_axis_symmetry(self) -> None:
        q, elbows = ik((0.0, 0.0, 0.32))
        np.testing.assert_allclose(q, [q[0]] * 3, atol=1e-12)
        elbow_z = [float(e[2]) for e in elbows]
        np.testing.assert_allclose(elbow_z, [elbow_z[0]] * 3, atol=1e-12)
        radial = [float(np.linalg.norm(e[:2])) for e in elbows]
        np.testing.assert_allclose(radial, [radial[0]] * 3, atol=1e-12)

    def test_lower_centre_point_needs_larger_angles(self) -> None:
        angles = [float(ik((0.0, 0.0, z))[0][0]) for z in (0.38, 0.34, 0.30, 0.25)]
        self.assertEqual(angles, sorted(angles))

    def test_rotation_by_120_degrees_permutates_angles(self) -> None:
        point = np.array([0.07, -0.03, 0.29])
        q, _elbows = ik(point)
        theta = 2.0 * math.pi / 3.0
        rotation = np.array(
            [
                [math.cos(theta), -math.sin(theta), 0.0],
                [math.sin(theta), math.cos(theta), 0.0],
                [0.0, 0.0, 1.0],
            ]
        )
        q_rotated, _elbows_rotated = ik(rotation @ point)
        # Arm i of the original point becomes arm i+1 after a +120 degree
        # rotation (azimuths 90, 210, 330 degrees).
        np.testing.assert_allclose(q_rotated, np.roll(q, 1), atol=1e-10)


class TestGeometricInvariants(unittest.TestCase):
    def test_return_shape_and_finiteness(self) -> None:
        for point in REACHABLE_POINTS:
            with self.subTest(point=point):
                q, elbows = ik(point)
                self.assertEqual(np.shape(q), (3,))
                self.assertEqual(len(elbows), 3)
                self.assertTrue(np.all(np.isfinite(q)))
                for elbow in elbows:
                    self.assertEqual(np.shape(elbow), (3,))
                    self.assertTrue(np.all(np.isfinite(elbow)))

    def test_link_lengths_and_elbow_reconstruction(self) -> None:
        """Round-trip: q must rebuild the elbow, and both link lengths
        (shoulder->elbow = L1, elbow->platform anchor = L2) must hold."""
        for point_tuple in REACHABLE_POINTS:
            point = np.asarray(point_tuple, dtype=float)
            q, elbows = ik(point)
            for i, phi in enumerate(PHIS):
                with self.subTest(point=point_tuple, arm=i):
                    elbow = np.asarray(elbows[i], dtype=float)
                    np.testing.assert_allclose(
                        elbow, elbow_from_angle(float(q[i]), float(phi)), atol=1e-12
                    )
                    self.assertAlmostEqual(
                        float(np.linalg.norm(elbow - shoulder(float(phi)))),
                        L1,
                        places=12,
                    )
                    self.assertAlmostEqual(
                        float(
                            np.linalg.norm(
                                elbow - platform_anchor(point, float(phi))
                            )
                        ),
                        L2,
                        places=12,
                    )
                    # Elbow stays in its arm's radial/vertical plane.
                    tangential_offset = float(
                        (elbow - shoulder(float(phi))) @ tangential_unit(float(phi))
                    )
                    self.assertAlmostEqual(tangential_offset, 0.0, places=12)

    def test_input_forms_agree_and_input_is_not_mutated(self) -> None:
        as_list = [0.05, -0.04, 0.30]
        as_tuple = tuple(as_list)
        as_array = np.array(as_list, dtype=float)
        original = as_array.copy()
        q_list, _ = ik(as_list)
        q_tuple, _ = ik(as_tuple)
        q_array, _ = ik(as_array)
        np.testing.assert_allclose(q_list, q_tuple, atol=0.0)
        np.testing.assert_allclose(q_list, q_array, atol=0.0)
        np.testing.assert_array_equal(as_array, original)

    def test_deterministic(self) -> None:
        q1, elbows1 = ik((0.03, 0.04, 0.29))
        q2, elbows2 = ik((0.03, 0.04, 0.29))
        np.testing.assert_array_equal(q1, q2)
        for e1, e2 in zip(elbows1, elbows2):
            np.testing.assert_array_equal(e1, e2)


class TestWorkspaceLimits(unittest.TestCase):
    def test_unreachable_points_raise_value_error(self) -> None:
        unreachable = [
            (0.0, 0.0, 2.0),  # far above the base
            (0.0, 0.0, -1.0),  # far below
            (0.0, 0.0, 0.62),  # at base height on the axis
            (0.0, 0.0, 0.0),  # too low on the axis
            (0.5, 0.0, 0.32),  # too far sideways
            (0.0, 0.5, 0.32),
            (2.0, 0.0, 0.32),
        ]
        for point in unreachable:
            with self.subTest(point=point):
                with self.assertRaisesRegex(ValueError, "unreachable"):
                    ik(point)

    def test_wrong_shape_or_type_raises_value_error(self) -> None:
        for bad in [(0.0, 0.0), (0.0, 0.0, 0.32, 0.0), ("a", 0.0, 0.32)]:
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    ik(bad)

    def test_nan_input_raises_instead_of_returning_nan(self) -> None:
        # NaN in any coordinate, in any accepted input form.
        bad_points = [
            (float("nan"), 0.0, 0.32),
            (0.0, float("nan"), 0.32),
            (0.0, 0.0, float("nan")),
            [0.0, float("nan"), 0.32],
            np.array([0.0, 0.0, np.nan]),
            None,
        ]
        for point in bad_points:
            with self.subTest(point=point):
                with self.assertRaisesRegex(ValueError, "three finite coordinates"):
                    ik(point)

    def test_inf_input_raises_instead_of_returning_nan(self) -> None:
        bad_points = [
            (float("inf"), 0.0, 0.32),
            (0.0, float("-inf"), 0.32),
            (0.0, 0.0, float("inf")),
            [0.0, 0.0, float("-inf")],
            np.array([np.inf, 0.0, 0.32]),
        ]
        for point in bad_points:
            with self.subTest(point=point):
                with self.assertRaisesRegex(ValueError, "three finite coordinates"):
                    ik(point)


class TestAngleLimits(unittest.TestCase):
    def test_operational_points_are_within_sdf_joint_limits(self) -> None:
        for point in REACHABLE_POINTS:
            with self.subTest(point=point):
                q, _elbows = ik(point)
                self.assertTrue(
                    np.all(q >= JOINT_LIMIT_LOWER),
                    f"q={q} below SDF lower limit {JOINT_LIMIT_LOWER} at {point}",
                )
                self.assertTrue(
                    np.all(q <= JOINT_LIMIT_UPPER),
                    f"q={q} above SDF upper limit {JOINT_LIMIT_UPPER} at {point}",
                )

    def test_angles_are_principal_values(self) -> None:
        for point in REACHABLE_POINTS:
            with self.subTest(point=point):
                q, _elbows = ik(point)
                self.assertTrue(np.all(q > -math.pi))
                self.assertTrue(np.all(q <= math.pi))

    def test_ik_does_not_enforce_sdf_joint_limits(self) -> None:
        """Characterisation, not a defect claim: ik() is pure geometry.

        These points are geometrically reachable but need angles outside
        the motor limits gen_world.py writes into the SDF
        (-0.35..1.45 rad), so callers must keep targets inside the
        operational workspace or check/clamp q themselves.
        """
        q_high_centre, _ = ik((0.0, 0.0, 0.40))
        self.assertTrue(np.all(q_high_centre < JOINT_LIMIT_LOWER))

        q_far_side, _ = ik((0.23, 0.02, 0.32))
        self.assertTrue(np.any(q_far_side > JOINT_LIMIT_UPPER))


class TestReachBoundary(unittest.TestCase):
    """Agent 4 #18 remainder after Agent 17's non-finite guard landed."""

    def test_tangential_offset_beyond_forearm_raises(self) -> None:
        # |dt| > L2 for at least one arm: geometrically unreachable even
        # though the planar (du, dz) problem alone might look solvable.
        for point in [(0.0, 0.9, 0.34), (0.9, 0.0, 0.34), (0.0, -0.9, 0.30)]:
            with self.subTest(point=point):
                with self.assertRaisesRegex(ValueError, "unreachable"):
                    ik(point)

    def test_pick_place_volumes_stay_finite_with_forearm_length(self) -> None:
        # Pick volume (belt y~0, descend z=0.262) and place volume
        # (bins y=-0.165, x=-0.115..0.115, z=0.32..0.36) from main.py.
        points = [
            (x, y, z)
            for x in np.linspace(-0.15, 0.15, 7)
            for y in np.linspace(-0.04, 0.04, 3)
            for z in (0.262, 0.30, 0.36)
        ] + [
            (x, y, z)
            for x in np.linspace(-0.13, 0.13, 5)
            for y in (-0.18, -0.165, -0.15)
            for z in (0.32, 0.36)
        ]
        for point_tuple in points:
            point = np.asarray(point_tuple, dtype=float)
            q, elbows = ik(point)
            self.assertTrue(np.all(np.isfinite(q)), point_tuple)
            for i, phi in enumerate(PHIS):
                attach = point + RP * radial_unit(float(phi))
                self.assertAlmostEqual(
                    float(np.linalg.norm(np.asarray(elbows[i]) - attach)),
                    L2,
                    places=9,
                )



class TestQMinBoundaryAndRoundTrip(unittest.TestCase):
    """Issue #158: Q_MIN boundary and FK/IK round-trip at corners.

    Q_MIN is scenario.py's name for JOINT_LIMIT_LOWER (-0.35 rad),
    the SDF motor lower limit; ik() does not enforce it, so the
    boundary is where a centre-axis target starts commanding past
    the limit (the stacked-layer saturation scenario.py documents).
    """

    def test_q_min_boundary_on_centre_axis(self) -> None:
        # q decreases monotonically as centre-axis z rises; bisect the
        # analytic solution for q == Q_MIN between HOME (q ~ 0) and
        # z=0.40 (already past Q_MIN, see TestAngleLimits).
        lo, hi = 0.3539, 0.40
        self.assertGreater(analytic_centre_angle(lo), JOINT_LIMIT_LOWER)
        self.assertLess(analytic_centre_angle(hi), JOINT_LIMIT_LOWER)
        for _ in range(80):
            mid = (lo + hi) / 2.0
            if analytic_centre_angle(mid) > JOINT_LIMIT_LOWER:
                lo = mid
            else:
                hi = mid
        z_star = (lo + hi) / 2.0
        q, _elbows = ik((0.0, 0.0, z_star))
        np.testing.assert_allclose(q, [JOINT_LIMIT_LOWER] * 3, atol=1e-7)
        # 1 mm either side crosses the limit in the expected direction.
        q_below, _ = ik((0.0, 0.0, z_star - 0.001))
        q_above, _ = ik((0.0, 0.0, z_star + 0.001))
        self.assertTrue(np.all(q_below > JOINT_LIMIT_LOWER))
        self.assertTrue(np.all(q_above < JOINT_LIMIT_LOWER))
        # The boundary pose itself round-trips through FK.
        np.testing.assert_allclose(
            forward_kinematics(q), [0.0, 0.0, z_star], atol=1e-9
        )

    def test_fk_ik_round_trip_at_workspace_corners(self) -> None:
        # Corners of the pick volume (x +-0.15, y +-0.04, descend
        # z=0.262 / transit z=0.36) and place volume (bins x +-0.13,
        # y -0.18..-0.15, z 0.32..0.36) used in TestReachBoundary.
        corners = [
            (x, y, z)
            for x in (-0.15, 0.15)
            for y in (-0.04, 0.04)
            for z in (0.262, 0.36)
        ] + [
            (x, y, z)
            for x in (-0.13, 0.13)
            for y in (-0.18, -0.15)
            for z in (0.32, 0.36)
        ]
        for point in corners:
            with self.subTest(point=point):
                q, _elbows = ik(point)
                np.testing.assert_allclose(
                    forward_kinematics(q), np.asarray(point, dtype=float),
                    atol=1e-9,
                )

    def test_unreachable_just_beyond_reach_boundary(self) -> None:
        # Bisect the centre-axis reach boundary itself, not just far
        # points: the reachable side stays finite, the other side
        # raises ValueError, with no NaN angles in between.
        def reachable(z: float) -> bool:
            try:
                q, _elbows = ik((0.0, 0.0, z))
            except ValueError:
                return False
            return bool(np.all(np.isfinite(q)))

        # Upper boundary: z=0.40 reachable, base height unreachable.
        lo, hi = 0.40, 0.62
        self.assertTrue(reachable(lo))
        self.assertFalse(reachable(hi))
        for _ in range(60):
            mid = (lo + hi) / 2.0
            if reachable(mid):
                lo = mid
            else:
                hi = mid
        self.assertLess(hi - lo, 1e-9)
        self.assertTrue(reachable(lo))
        with self.assertRaisesRegex(ValueError, "unreachable"):
            ik((0.0, 0.0, hi))

        # Lower boundary: z=0.25 reachable, z=0 unreachable.
        lo, hi = 0.0, 0.25
        self.assertFalse(reachable(lo))
        self.assertTrue(reachable(hi))
        for _ in range(60):
            mid = (lo + hi) / 2.0
            if reachable(mid):
                hi = mid
            else:
                lo = mid
        self.assertLess(hi - lo, 1e-9)
        self.assertTrue(reachable(hi))
        with self.assertRaisesRegex(ValueError, "unreachable"):
            ik((0.0, 0.0, lo))


if __name__ == "__main__":
    unittest.main(verbosity=2)
