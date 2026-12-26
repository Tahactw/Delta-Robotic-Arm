"""Tests for scripts/pid_pd_metrics.py (#84). Stdlib only.

Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import math
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import pid_pd_metrics as pp  # noqa: E402


class TestMetricsMath(unittest.TestCase):
    def test_known_signal(self):
        # err constant 0.1, tau constant cap -> rms .1, sat 100%
        s = {"t": [0.0, 1.0, 2.0], "err": [0.1] * 3,
             "tau": [pp.TORQUE_CAP_NM] * 3}
        m = pp.metrics(s)
        self.assertAlmostEqual(m["error_rms_rad"], 0.1)
        self.assertAlmostEqual(m["saturation_percent"], 100.0)
        self.assertAlmostEqual(m["torque_integral_abs_nm_s"],
                               pp.TORQUE_CAP_NM * 2.0)

    def test_settling_and_overshoot(self):
        # q overshoots step 1.0 to 1.1 (10%), err inside 2% after t=2
        s = {"t": [0.0, 1.0, 2.0, 3.0], "q": [0.0, 1.1, 1.0, 1.0],
             "err": [1.0, -0.1, 0.0, 0.0], "tau": [0.0] * 4}
        m = pp.metrics(s, step=1.0)
        self.assertAlmostEqual(m["overshoot_percent"], 10.0)
        self.assertEqual(m["settling_time_s"], 2.0)

    def test_never_settles_is_none(self):
        s = {"t": [0.0, 1.0], "q": [0.0, 0.5], "err": [1.0, 0.5],
             "tau": [0.0, 0.0]}
        self.assertIsNone(pp.metrics(s, step=1.0)["settling_time_s"])


class TestAnalyticComparison(unittest.TestCase):
    def test_pd_steady_error_is_disturbance_over_kp(self):
        s = pp.simulate(0.0, step=0.2, disturbance=0.10, duration=3.0)
        self.assertAlmostEqual(s["err"][-1], 0.10 / pp.KP, delta=2e-3)

    def test_pid_reduces_steady_error_but_integral_authority_capped(self):
        pid = pp.simulate(pp.KI, step=0.2, disturbance=0.10)
        pd = pp.simulate(0.0, step=0.2, disturbance=0.10)
        self.assertLess(abs(pid["err"][-1]), abs(pd["err"][-1]))
        # ki*clamp = 0.036 N*m max integral torque < 0.10 disturbance,
        # so PID cannot fully cancel it: final error stays positive.
        self.assertGreater(pid["err"][-1], 0.0)

    def test_torque_never_exceeds_cap(self):
        for ki in (pp.KI, 0.0):
            s = pp.simulate(ki, step=1.0, disturbance=0.5)
            self.assertLessEqual(max(abs(x) for x in s["tau"]),
                                 pp.TORQUE_CAP_NM + 1e-12)

    def test_no_disturbance_both_settle(self):
        for ki in (pp.KI, 0.0):
            m = pp.metrics(pp.simulate(ki, disturbance=0.0), step=0.2)
            self.assertIsNotNone(m["settling_time_s"])
            self.assertLess(abs(m["error_final_rad"]), 0.004)


class TestLogMode(unittest.TestCase):
    def _write(self, rows, header="t,q0,q1,q2,qdes0,qdes1,qdes2,"
                                  "tau0,tau1,tau2"):
        fh = tempfile.NamedTemporaryFile("w", suffix=".csv",
                                         delete=False)
        fh.write(header + "\n" + "\n".join(rows) + "\n")
        fh.close()
        self.addCleanup(os.unlink, fh.name)
        return fh.name

    def test_read_log_aggregates_joints(self):
        p = self._write(["0,0,0,0,0.1,0.1,0.1,0.2,0.2,0.2",
                         "1,0.1,0.1,0.1,0.1,0.1,0.1,0,0,0"])
        m = pp.metrics(pp.read_log(p))
        self.assertEqual(m["samples"], 6)
        self.assertAlmostEqual(m["error_max_abs_rad"], 0.1)

    def test_log_torque_integral_not_tripled_timestamp(self):
        # 2 rows 1 s apart, tau=0.2/joint then 0: per-joint trapz
        # 0.1 N*m*s, total 0.3. Flattened-t dt would give ~1/3 of it.
        p = self._write(["0,0,0,0,0.1,0.1,0.1,0.2,0.2,0.2",
                         "1,0.1,0.1,0.1,0.1,0.1,0.1,0,0,0"])
        s = pp.read_log(p)
        self.assertEqual(s["dt_s"], 1.0)
        self.assertAlmostEqual(
            pp.metrics(s)["torque_integral_abs_nm_s"], 0.3)

    def test_old_format_log_rejected_named(self):
        p = self._write(["0,0,0,0,0,0,0"], header="t,q0,q1,q2,"
                                                  "tau0,tau1,tau2")
        with self.assertRaisesRegex(ValueError, "qdes0"):
            pp.read_log(p)


if __name__ == "__main__":
    unittest.main()
