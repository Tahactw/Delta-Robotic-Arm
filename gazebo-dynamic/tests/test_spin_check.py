#!/usr/bin/env python3
"""Synthetic tests for spin_check.py (Issue #128). Stdlib unittest only."""

import csv
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import spin_check  # noqa: E402


def write_log(path, spin_fn, n=400, dt=0.01, header=None, saturated_fn=None,
              suction_fn=None, twist=12.5, cube_lat=3.25):
    header = header or spin_check.EXPECTED_HEADER
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header)
        writer.writeheader()
        for i in range(n):
            t = i * dt
            row = {c: 0.0 for c in header}
            row["t"] = t
            row["suction"] = suction_fn(t) if suction_fn else 0
            row["saturated"] = saturated_fn(t) if saturated_fn else 0
            row["rod_twist_max_deg"] = twist
            row["cube_lat_mm"] = cube_lat
            row["engaged"] = 1
            row["suction_force_n"] = 2.0
            for j in range(6):
                if f"spin{j}" in row:
                    row[f"spin{j}"] = spin_fn(t, j)
            writer.writerow(row)


class SpinCheckTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "control_log_seed7.csv"

    def tearDown(self):
        self.tmp.cleanup()

    def test_tau_recovery_multiple(self):
        for tau_true in (0.05, 0.10, 0.30):
            write_log(self.path,
                      lambda t, j, tau=tau_true: 5.0 * math.exp(-t / tau) + 0.01)
            result = spin_check.analyse(str(self.path))
            self.assertEqual(result["stop"], [])
            self.assertTrue(result["header_matches_32col"])
            tau_fit = result["tau_fit_median_s"]
            self.assertIsNotNone(tau_fit)
            self.assertAlmostEqual(tau_fit, tau_true, delta=0.02)

    def test_all_zero_spin_fails(self):
        write_log(self.path, lambda t, j: 0.0)
        result = spin_check.analyse(str(self.path))
        self.assertEqual(len(result["stop"]), 6)
        self.assertEqual(spin_check.main([str(self.path)]), 1)

    def test_missing_spin_column_fails(self):
        header = [c for c in spin_check.EXPECTED_HEADER if c != "spin3"]
        write_log(self.path, lambda t, j: 0.5, header=header)
        result = spin_check.analyse(str(self.path))
        self.assertEqual(result["rows"], 0)
        self.assertTrue(any("header mismatch" in p for p in result["problems"]))
        self.assertEqual(spin_check.main([str(self.path)]), 2)

    def test_forcing_exclusion(self):
        # Saturated during the decay tail -> tau excluded, episode flagged.
        write_log(self.path, lambda t, j: 5.0 * math.exp(-t / 0.1) + 0.01,
                  saturated_fn=lambda t: 1 if t < 0.2 else 0)
        result = spin_check.analyse(str(self.path))
        ep = result["rods"]["spin0"]["episodes"][0]
        self.assertTrue(ep["forced_overlap"])
        self.assertIsNone(ep["tau_fit_s"])

    def test_valid_32col_twist_summary_and_exit0(self):
        write_log(self.path, lambda t, j: 0.5 * math.exp(-t / 0.1) + 0.02)
        result = spin_check.analyse(str(self.path))
        self.assertEqual(result["header_cols"], 32)
        self.assertEqual(result["rod_twist_max_deg"]["max"], 12.5)
        self.assertAlmostEqual(result["cube_lat_mm"]["mean"], 3.25)
        self.assertEqual(spin_check.main([str(self.path)]), 0)

    def test_header_extra_or_reordered_exit2(self):
        for header in (spin_check.EXPECTED_HEADER + ["extra"],
                       list(reversed(spin_check.EXPECTED_HEADER))):
            write_log(self.path, lambda t, j: 0.5, header=header)
            result = spin_check.analyse(str(self.path))
            self.assertTrue(result["unusable"])
            self.assertEqual(spin_check.main([str(self.path)]), 2)

    def test_forcing_in_fitted_tail_beyond_episode_excluded(self):
        # Episode ends ~0.16s; saturation at 0.20s is inside fitted tail.
        write_log(self.path, lambda t, j: 5.0 * math.exp(-t / 0.1) + 0.01,
                  saturated_fn=lambda t: 1 if 0.19 < t < 0.21 else 0)
        result = spin_check.analyse(str(self.path))
        ep = result["rods"]["spin0"]["episodes"][0]
        self.assertTrue(ep["forced_overlap"])
        self.assertIsNone(ep["tau_fit_s"])

    def test_nonfinite_spin_stop_exit1(self):
        write_log(self.path, lambda t, j: float("nan") if t > 0.5 else 0.5)
        result = spin_check.analyse(str(self.path))
        self.assertIn("non-finite/unparseable spin values", result["stop"])
        self.assertEqual(spin_check.main([str(self.path)]), 1)

    def test_multifile_precedence_both_orders(self):
        good = Path(self.tmp.name) / "good.csv"
        stop = Path(self.tmp.name) / "stop.csv"
        write_log(good, lambda t, j: 0.5)
        write_log(stop, lambda t, j: 0.0)
        self.assertEqual(spin_check.main([str(stop), "/nonexistent/x.csv"]), 2)
        self.assertEqual(spin_check.main(["/nonexistent/x.csv", str(stop)]), 2)
        self.assertEqual(spin_check.main([str(good), str(stop)]), 1)
        self.assertEqual(spin_check.main([str(stop), str(good)]), 1)

    def test_short_log_boundary(self):
        write_log(self.path, lambda t, j: 0.5, n=9)
        self.assertTrue(spin_check.analyse(str(self.path))["unusable"])
        self.assertEqual(spin_check.main([str(self.path)]), 2)
        write_log(self.path, lambda t, j: 0.5, n=10)
        self.assertFalse(spin_check.analyse(str(self.path))["unusable"])
        # Malformed rows reducing usable below 10 also unusable.
        write_log(self.path, lambda t, j: 0.5, n=12,
                  suction_fn=lambda t: "bad" if t < 0.03 else 0)
        result = spin_check.analyse(str(self.path))
        self.assertLess(result["rows"], 10)
        self.assertTrue(result["unusable"])

    def test_json_schema_identical_all_outcomes(self):
        import json as _json
        import subprocess
        good = Path(self.tmp.name) / "good.csv"
        stop = Path(self.tmp.name) / "stop.csv"
        short = Path(self.tmp.name) / "short.csv"
        empty = Path(self.tmp.name) / "empty.csv"
        write_log(good, lambda t, j: 0.5)
        write_log(stop, lambda t, j: 0.0)
        write_log(short, lambda t, j: 0.5, n=3)
        empty.write_text("")
        header_only = Path(self.tmp.name) / "header.csv"
        write_log(header_only, lambda t, j: 0.5, n=0)
        paths = [str(good), str(stop), str(short), str(empty),
                 str(header_only), self.tmp.name, "/nonexistent/x.csv"]
        out = subprocess.run([sys.executable, spin_check.__file__, "--json",
                              *paths], capture_output=True, text=True)
        self.assertEqual(out.returncode, 2)
        data = _json.loads(out.stdout)
        self.assertEqual(len(data), len(paths))
        keysets = {tuple(sorted(d.keys())) for d in data}
        self.assertEqual(len(keysets), 1, keysets)
        for d in data:
            for col in ("rod_twist_max_deg", "cube_lat_mm"):
                self.assertEqual(set(d[col]), {"max", "mean", "valid_rows"})

    def test_missing_file_exit2(self):
        self.assertEqual(spin_check.main(["/nonexistent/log.csv"]), 2)


if __name__ == "__main__":
    unittest.main()
