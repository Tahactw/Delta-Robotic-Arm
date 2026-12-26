"""Static contract test for octave-pid-b/05-verification-A20.md (#383).

Read-only text/JSON: final verdicts + evidence IDs, bench trace to
pid_compare.json (peak torque 1.40 all cases), explicit bounds stay
not-measured. No Octave, no simulation, no invented numbers.
"""
import json
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOC = ROOT / "octave-pid-b" / "05-verification-A20.md"
BENCH = ROOT / "gazebo-dynamic" / "results" / "pid_compare.json"


class TestOctaveVerificationA20Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.txt = DOC.read_text(encoding="utf-8")
        cls.bench_raw = BENCH.read_bytes()

    def test_final_verdicts_all_pass_with_ids(self):
        for token in ("A15 inventory (#185/PR #192): **pass**",
                      "A16 Octave script (#186/PR #190): **pass**",
                      "8097873181",
                      "A17 graphs (#187/PR #197 merged `911c20d3`, evidence 8098663019)",
                      "A19 metrics (#188/PR #195 merged `636decec`, evidence 8098093336)"):
            self.assertIn(token, self.txt)

    def test_bench_source_size_and_peak_torque(self):
        self.assertEqual(len(self.bench_raw), 3539)
        data = json.loads(self.bench_raw)
        cases = data["cases"] if isinstance(data, dict) and "cases" in data else data
        peaks = []
        def walk(obj):
            if isinstance(obj, dict):
                for k, v in obj.items():
                    if "peak" in k.lower() and "torque" in k.lower() \
                            and isinstance(v, (int, float)):
                        peaks.append(v)
                    walk(v)
            elif isinstance(obj, list):
                for v in obj:
                    walk(v)
        walk(cases)
        self.assertGreaterEqual(len(peaks), 4)
        for peak in peaks:
            self.assertAlmostEqual(peak, 1.40, places=6)
        self.assertIn("peak torque 1.4 N*m in all cases", self.txt)

    def test_bounds_stay_explicit_not_measured(self):
        for token in ("A15's own run remains `not-measured`",
                      "time response NOT MEASURED",
                      "Not-measured stands: PD Gazebo response, raw bench series, analytic",
                      "settling, Gazebo payload field",
                      "No invented numbers"):
            self.assertIn(token, self.txt)

    def test_no_bound_upgraded_to_measured(self):
        for forbidden in ("PD Gazebo response measured",
                          "time response measured",
                          "A15's own run measured",
                          "payload field measured"):
            self.assertNotIn(forbidden, self.txt)


if __name__ == "__main__":
    unittest.main()
