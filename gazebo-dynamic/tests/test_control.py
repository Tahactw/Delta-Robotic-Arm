"""Tests for gazebo-dynamic/scripts/control.py (issue #5). Stdlib only.

Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import control  # noqa: E402


def sampled_extrema(profile, n=4000):
    s_end = v_max = a_max = j_max = 0.0
    for i in range(n + 1):
        s, v, a, j = profile.sample(profile.duration * i / n)
        s_end = s
        v_max = max(v_max, abs(v))
        a_max = max(a_max, abs(a))
        j_max = max(j_max, abs(j))
    return s_end, v_max, a_max, j_max


class TestSCurve(unittest.TestCase):
    def assert_profile_ok(self, distance, vmax, amax, jmax):
        p = control.SCurveProfile(distance, vmax, amax, jmax)
        s_end, v_max, a_max, j_max = sampled_extrema(p)
        self.assertAlmostEqual(s_end, distance, places=9)
        self.assertLessEqual(v_max, vmax + 1e-9)
        self.assertLessEqual(a_max, amax + 1e-9)
        self.assertLessEqual(j_max, jmax + 1e-9)
        self.assertEqual(p.sample(0.0), (0.0, 0.0, 0.0, 0.0))
        self.assertEqual(p.sample(p.duration)[1:], (0.0, 0.0, 0.0))
        # monotone progress, no overshoot
        prev = 0.0
        for i in range(201):
            s = p.sample(p.duration * i / 200)[0]
            if distance >= 0:
                self.assertGreaterEqual(s + 1e-12, prev)
                self.assertLessEqual(s, distance + 1e-12)
            prev = s
        return p

    def test_cruise_reaching_amax(self):
        p = self.assert_profile_ok(0.185, 0.30, 2.0, 20.0)
        self.assertAlmostEqual(p.peak_velocity, 0.30, places=9)
        self.assertAlmostEqual(p.peak_acceleration, 2.0, places=9)

    def test_cruise_without_reaching_amax(self):
        # vmax < amax^2/jmax: triangular acceleration, still cruises
        p = self.assert_profile_ok(0.5, 0.10, 5.0, 10.0)
        self.assertAlmostEqual(p.peak_velocity, 0.10, places=9)
        self.assertLess(p.peak_acceleration, 5.0)

    def test_no_cruise_reaching_amax(self):
        p = self.assert_profile_ok(0.05, 1.0, 2.0, 20.0)
        self.assertLess(p.peak_velocity, 1.0)
        self.assertAlmostEqual(p.peak_acceleration, 2.0, places=9)

    def test_short_move_reaching_neither(self):
        p = self.assert_profile_ok(0.005, 1.0, 2.0, 20.0)
        self.assertLess(p.peak_velocity, 1.0)
        self.assertLess(p.peak_acceleration, 2.0)

    def test_negative_and_zero_distance(self):
        self.assert_profile_ok(-0.185, 0.30, 2.0, 20.0)
        p = control.SCurveProfile(0.0, 0.3, 2.0, 20.0)
        self.assertEqual(p.duration, 0.0)
        self.assertEqual(p.sample(1.0), (0.0, 0.0, 0.0, 0.0))

    def test_jerk_bounded_at_joins_unlike_smoothstep(self):
        # Cubic smoothstep over the same distance/duration steps jerk by
        # 12*d/T^3 at the joins; the S-curve never exceeds its cap.
        p = control.SCurveProfile(0.185, 0.30, 2.0, 20.0)
        _s, _v, _a, j_max = sampled_extrema(p)
        self.assertLessEqual(j_max, 20.0 + 1e-9)

    def test_invalid_caps(self):
        with self.assertRaises(ValueError):
            control.SCurveProfile(0.1, 0.0, 2.0, 20.0)

    def test_path_segment_endpoints_and_caps(self):
        seg = control.PathSegment((0.0, 0.0, 0.150), (0.115, 0.145, 0.150),
                                  vmax=0.30, amax=2.0, jmax=20.0)
        pos, vel, _acc = seg.at(seg.duration)
        for got, want in zip(pos, (0.115, 0.145, 0.150)):
            self.assertAlmostEqual(got, want, places=9)
        self.assertEqual(vel, (0.0, 0.0, 0.0))
        for i in range(401):
            _pos, vel, acc = seg.at(seg.duration * i / 400)
            self.assertLessEqual(math.sqrt(sum(v * v for v in vel)),
                                 0.30 + 1e-9)
            self.assertLessEqual(math.sqrt(sum(a * a for a in acc)),
                                 2.0 + 1e-9)


class TestFeedforward(unittest.TestCase):
    def test_gravity_sign_and_scale(self):
        # theta=0 (arm horizontal): holding torque negative (gravity
        # assists increasing theta), magnitude from explicit masses.
        tau = control.gravity_inertia_feedforward([0.0], [0.0])[0]
        p = control.FeedforwardParams()
        tip = 2 * p.rod_mass + (p.effector_mass + p.payload_mass) / 3
        expected = -9.81 * (p.upper_arm_mass * p.upper_arm_com
                            + tip * p.l_upper)
        self.assertAlmostEqual(tau, expected, places=12)
        self.assertLess(tau, 0.0)
        self.assertLess(abs(tau), control.TORQUE_CAP_NM)

    def test_vertical_arm_no_gravity_torque_and_inertia_term(self):
        tau = control.gravity_inertia_feedforward([math.pi / 2], [10.0])[0]
        self.assertGreater(tau, 0.0)  # pure inertia term
        tau0 = control.gravity_inertia_feedforward([math.pi / 2], [0.0])[0]
        self.assertAlmostEqual(tau0, 0.0, places=12)

    def test_payload_increases_feedforward(self):
        light = control.gravity_inertia_feedforward(
            [0.35], [0.0], control.FeedforwardParams(payload_mass=0.05))[0]
        heavy = control.gravity_inertia_feedforward(
            [0.35], [0.0], control.FeedforwardParams(payload_mass=0.5))[0]
        self.assertGreater(abs(heavy), abs(light))

    def test_dynamic_model_feedforward_scale(self):
        # gen_world masses: holding torque at q=0 is ~0.164 N*m with a
        # 50 g cube, ~0.143 N*m without -- the plugin adds the baseline
        # residual bias on top (see CONTROL.md), cap stays 1.40.
        with_cube = control.gravity_inertia_feedforward([0.0], [0.0])[0]
        without = control.gravity_inertia_feedforward(
            [0.0], [0.0], control.FeedforwardParams(payload_mass=0.0))[0]
        self.assertAlmostEqual(with_cube, -0.164, places=3)
        self.assertAlmostEqual(without, -0.143, places=3)


class TestTorqueController(unittest.TestCase):
    def test_cap_never_exceeded(self):
        c = control.TorqueController(kp=100.0, kd=10.0, ki=50.0)
        for _ in range(100):
            tau = c.step(error=1.0, error_dot=1.0, feedforward=0.5, dt=0.01)
            self.assertLessEqual(abs(tau), 1.40)
        self.assertEqual(c.saturation_fraction, 1.0)

    def test_anti_windup_freezes_integrator_while_saturated(self):
        c = control.TorqueController(kp=100.0, kd=0.0, ki=10.0)
        for _ in range(50):
            c.step(error=1.0, error_dot=0.0, feedforward=0.0, dt=0.01)
        self.assertEqual(c.integral, 0.0)

    def test_integrates_when_unsaturated_and_recovers(self):
        c = control.TorqueController(kp=1.0, kd=0.0, ki=1.0)
        c.step(error=0.1, error_dot=0.0, feedforward=0.0, dt=0.1)
        self.assertAlmostEqual(c.integral, 0.01)
        self.assertEqual(c.saturation_fraction, 0.0)


class TestBacklashAndPlacement(unittest.TestCase):
    def test_backlash_bias_follows_approach_direction(self):
        b = control.BacklashCompensator(deadband=0.01)
        self.assertAlmostEqual(b.compensate(0.5, 0.0), 0.505)
        self.assertAlmostEqual(b.compensate(0.0, 0.5), -0.005)
        self.assertEqual(b.deadband, 0.01)  # deadband itself unchanged

    def test_drop_points_distinct_inside_box_and_layer_after_grid(self):
        # Actual dynamic bin (gen_world boxbin): 0.105 m outer, 6 mm
        # walls -> 0.099 m interior; cube 0.04 m; release z 0.32 m.
        planner = control.DropPlanner(centre=(0.0, -0.165),
                                      interior=(0.099, 0.099),
                                      cube_size=0.04, release_z=0.32)
        self.assertEqual(planner.grid_size, 4)
        points = [planner.drop_point(i) for i in range(planner.grid_size)]
        self.assertEqual(len({(x, y) for x, y, _z in points}),
                         planner.grid_size)
        for x, y, z in points:
            self.assertLessEqual(abs(x) + 0.02, 0.0495 + 1e-9)
            self.assertLessEqual(abs(y + 0.165) + 0.02, 0.0495 + 1e-9)
            self.assertEqual(z, 0.32)
        # first two drops (the 6-cube run) are 51 mm apart, wider than
        # the old two slots (~38 mm), so cubes cannot stack on contact
        (x0, y0, _), (x1, y1, _) = points[0], points[1]
        self.assertAlmostEqual(math.hypot(x1 - x0, y1 - y0), 0.051,
                               places=9)
        # next cube starts a new layer one cube-height up, same grid
        self.assertAlmostEqual(
            planner.drop_point(planner.grid_size)[2], 0.32 + 0.04)

    def test_drop_planner_rejects_tiny_box(self):
        with self.assertRaises(ValueError):
            control.DropPlanner((0, 0), (0.03, 0.03), 0.04, 0.32)


class TestPhaseLogger(unittest.TestCase):
    def test_summary_from_recorded_samples_only(self):
        log = control.PhaseLogger()
        log.record("carry", 1.40, closure_error=0.0018, tracking_error=0.002)
        log.record("carry", 0.70, closure_error=-0.0003)
        log.record("place", -0.20)
        summary = log.summary()
        self.assertEqual(summary["carry"]["samples"], 2)
        self.assertEqual(summary["carry"]["saturation_fraction"], 0.5)
        self.assertAlmostEqual(summary["carry"]["max_closure_error"], 0.0018)
        self.assertEqual(summary["place"]["saturation_fraction"], 0.0)
        self.assertIsNone(summary["place"]["max_closure_error"])



class TestMoveDuration(unittest.TestCase):
    """Gate repair: S-curve moves run at baseline quintic duration."""

    def test_matches_baseline_quintic(self):
        for distance, vmax in [(0.25, 0.45), (0.078, 0.25), (0.098, 0.35),
                               (0.30, 0.40), (0.04, 0.18), (0.30, 0.45),
                               (0.05, 0.45), (0.0, 0.45)]:
            self.assertAlmostEqual(
                control.move_duration(distance, vmax),
                max(0.35, 1.875 * distance / vmax), places=12)

    def test_rejects_nonpositive_vmax(self):
        with self.assertRaises(ValueError):
            control.move_duration(0.1, 0.0)


class TestActuatorModel(unittest.TestCase):
    """Issue #56: non-ideal actuator between command and applied q."""

    def test_first_command_defines_pose(self):
        m = control.ActuatorModel()
        self.assertEqual(m.step([0.1, -0.2, 0.3], 0.0), [0.1, -0.2, 0.3])

    def test_lag_converges_without_overshoot(self):
        m = control.ActuatorModel(tau_s=0.05, delay_s=0, deadband_rad=0,
                                  quantization_rad=0, rate_limit_rad_s=100)
        m.step([0.0, 0.0, 0.0], 0.0)
        prev = 0.0
        for _ in range(200):
            q = m.step([1.0, 1.0, 1.0], 0.01)[0]
            self.assertGreaterEqual(q, prev)
            self.assertLessEqual(q, 1.0)
            prev = q
        self.assertAlmostEqual(prev, 1.0, places=3)

    def test_rate_limit_and_delay(self):
        m = control.ActuatorModel(tau_s=0, delay_s=0.05, deadband_rad=0,
                                  quantization_rad=0, rate_limit_rad_s=1.0)
        m.step([0.0, 0.0, 0.0], 0.0)
        # Inside the delay window nothing moves.
        self.assertEqual(m.step([1.0, 0.0, 0.0], 0.01)[0], 0.0)
        q = 0.0
        for _ in range(20):
            q = m.step([1.0, 0.0, 0.0], 0.01)[0]
        self.assertLessEqual(q, 0.20)  # <= rate * elapsed after delay

    def test_deadband_and_quantization(self):
        m = control.ActuatorModel(tau_s=0, delay_s=0, deadband_rad=0.01,
                                  quantization_rad=0.005,
                                  rate_limit_rad_s=100)
        m.step([0.0, 0.0, 0.0], 0.0)
        self.assertEqual(m.step([0.004, 0.0, 0.0], 0.01)[0], 0.0)
        q = m.step([0.103, 0.0, 0.0], 0.01)[0]
        self.assertAlmostEqual(q / 0.005, round(q / 0.005), places=9)

    def test_rejects_bad_parameters(self):
        with self.assertRaises(ValueError):
            control.ActuatorModel(rate_limit_rad_s=0)
        with self.assertRaises(ValueError):
            control.ActuatorModel(tau_s=-1)

    def test_rejects_nonfinite_parameters(self):
        # Issue #156: NaN slips past <= 0 / < 0 range checks.
        for kwargs in [dict(tau_s=float("nan")),
                       dict(rate_limit_rad_s=float("inf")),
                       dict(deadband_rad=float("nan")),
                       dict(quantization_rad=float("inf")),
                       dict(delay_s=float("nan"))]:
            with self.subTest(kwargs=kwargs):
                with self.assertRaisesRegex(ValueError, "finite"):
                    control.ActuatorModel(**kwargs)

    def test_rejects_nonfinite_and_wrong_dimension_commands(self):
        m = control.ActuatorModel(tau_s=0, delay_s=0, deadband_rad=0,
                                  quantization_rad=0,
                                  rate_limit_rad_s=100)
        # A rejected first command must not establish the pose.
        with self.assertRaisesRegex(ValueError, "finite"):
            m.step([float("nan"), 0.0, 0.0], 0.0)
        self.assertEqual(m.step([0.0, 0.0, 0.0], 0.0), [0.0, 0.0, 0.0])
        for bad in ([float("inf"), 0.0, 0.0], [0.0, float("-inf"), 0.0],
                    [0.0, 0.0], [0.0, 0.0, 0.0, 0.0], []):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    m.step(bad, 0.01)
        for bad_dt in (float("nan"), float("inf")):
            with self.subTest(bad_dt=bad_dt):
                with self.assertRaisesRegex(ValueError, "finite"):
                    m.step([0.1, 0.0, 0.0], bad_dt)
        # State survived every rejection: next good step is normal.
        self.assertEqual(m.step([0.1, 0.0, 0.0], 0.01), [0.1, 0.0, 0.0])

    def test_reset_rejects_bad_pose_and_keeps_state(self):
        m = control.ActuatorModel(tau_s=0, delay_s=0, deadband_rad=0,
                                  quantization_rad=0,
                                  rate_limit_rad_s=100)
        m.reset([0.0, 0.0, 0.0])
        for bad in ([float("nan"), 0.0, 0.0], [0.0, 0.0]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    m.reset(bad)
        self.assertEqual(m.step([0.1, 0.0, 0.0], 0.01), [0.1, 0.0, 0.0])

    def test_quantization_never_exceeds_rate_limit(self):
        # rate*dt = 0.01; rounding 0.01 to a 0.006 grid gives 0.012,
        # an overshoot of quantization/3 before the fix (#156).
        for goal in (1.0, -1.0):
            with self.subTest(goal=goal):
                m = control.ActuatorModel(tau_s=0, delay_s=0,
                                          deadband_rad=0,
                                          quantization_rad=0.006,
                                          rate_limit_rad_s=1.0)
                m.step([0.0, 0.0, 0.0], 0.0)
                q = m.step([goal, 0.0, 0.0], 0.01)[0]
                self.assertLessEqual(abs(q), 0.01 + 1e-12)
                self.assertAlmostEqual(q / 0.006, round(q / 0.006),
                                       places=9)


class TestNonFiniteGuards(unittest.TestCase):
    """Issue #58: one NaN must not saturate torque / poison the integral."""

    def test_nan_error_rejected_and_integral_survives(self):
        c = control.TorqueController(8.0, 0.55, 1.2)
        with self.assertRaisesRegex(ValueError, "finite"):
            c.step(float("nan"), 0.0, 0.0, 0.001)
        self.assertEqual(c.integral, 0.0)
        # The next good step behaves normally instead of staying saturated.
        self.assertAlmostEqual(c.step(0.1, 0.0, 0.0, 0.001), 0.8)

    def test_nonfinite_step_inputs_rejected(self):
        c = control.TorqueController(8.0, 0.55, 1.2)
        for args in [(0.1, float("inf"), 0.0, 0.001),
                     (0.1, 0.0, float("nan"), 0.001),
                     (0.1, 0.0, 0.0, float("nan")),
                     (0.1, 0.0, 0.0, float("inf"))]:
            with self.subTest(args=args):
                with self.assertRaisesRegex(ValueError, "finite"):
                    c.step(*args)
        self.assertEqual((c.integral, c.total_time), (0.0, 0.0))

    def test_nonfinite_gains_and_cap_rejected(self):
        for kwargs in [dict(kp=float("nan"), kd=0.55),
                       dict(kp=8.0, kd=float("inf")),
                       dict(kp=8.0, kd=0.55, ki=float("nan")),
                       dict(kp=8.0, kd=0.55, cap=float("nan")),
                       dict(kp=8.0, kd=0.55, cap=float("inf"))]:
            with self.subTest(kwargs=kwargs):
                with self.assertRaisesRegex(ValueError, "finite"):
                    control.TorqueController(**kwargs)

    def test_feedforward_and_backlash_reject_nonfinite(self):
        with self.assertRaisesRegex(ValueError, "finite"):
            control.gravity_inertia_feedforward([float("nan")], [0.0])
        with self.assertRaisesRegex(ValueError, "finite"):
            control.gravity_inertia_feedforward([0.0], [float("inf")])
        with self.assertRaisesRegex(ValueError, "finite"):
            control.BacklashCompensator(float("nan"))
        comp = control.BacklashCompensator(0.004)
        with self.assertRaisesRegex(ValueError, "finite"):
            comp.compensate(float("nan"), 0.0)
        with self.assertRaisesRegex(ValueError, "finite"):
            comp.compensate(1.0, float("inf"))


if __name__ == "__main__":
    unittest.main()


class TestPidCompareBench(unittest.TestCase):
    """PID-A (#73): deterministic PD vs PID step bench."""

    def test_pd_vs_pid_payload(self):
        import pid_compare as pc
        pd_m, _ = pc.run_step(0.0, 0.05)
        pid_m, _ = pc.run_step(pc.KI_PID, 0.05)
        for m in (pd_m, pid_m):
            self.assertLessEqual(m["peak_torque_nm"], pc.TORQUE_CAP_NM)
            self.assertGreater(m["settling_s"], 0)
            self.assertLess(m["overshoot_pct"], 10)
        # Integral windup on the step makes PID settling no better
        # than PD here; the bench must keep showing that honestly.
        self.assertGreaterEqual(pid_m["settling_s"], pd_m["settling_s"])

    def test_gen_world_gain_env(self):
        import importlib, os
        import gen_world
        os.environ["DELTA_KI"] = "0"
        try:
            self.assertIn("<ki>0.0</ki>", gen_world.robot())
        finally:
            del os.environ["DELTA_KI"]
        self.assertNotIn("<ki>", gen_world.robot())
