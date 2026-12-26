"""Tests for scripts/suction_seal.py (issue #83). Stdlib only."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import suction_seal as ss  # noqa: E402


class TestSealedSuction(unittest.TestCase):
    def test_before_absolute_damping_slides(self):
        r = ss.simulate_lateral("absolute")
        # Matches seed evidence order: mean ~9 mm, p95 ~20 mm.
        self.assertGreater(r["mean_mm"], 5.0)
        self.assertGreater(r["max_mm"], 15.0)

    def test_after_relative_damping_sealed(self):
        r = ss.simulate_lateral("sealed")
        self.assertLess(r["mean_mm"], 1.0)
        self.assertLess(r["max_mm"], 2.0)
        self.assertLess(r["final_mm"], 0.1)

    def test_sealed_better_at_fast_and_slow_carry(self):
        for duration in (0.8, 1.2, 1.6):
            before = ss.simulate_lateral("absolute", duration=duration)
            after = ss.simulate_lateral("sealed", duration=duration)
            self.assertLess(after["max_mm"], before["max_mm"] / 10.0)

    def test_force_cap_respected_and_inputs_validated(self):
        for law in ("absolute", "sealed"):
            self.assertLessEqual(
                ss.simulate_lateral(law, distance=1.0, duration=0.3)
                ["peak_force_n"], ss.CAP_N)
        with self.assertRaises(ValueError):
            ss.simulate_lateral("weld")
        with self.assertRaises(ValueError):
            ss.simulate_lateral("sealed", duration=float("nan"))


if __name__ == "__main__":
    unittest.main()
