"""Unit tests for scripts/analyze_results.py (#227). Synthetic only."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import analyze_results as ar  # noqa: E402

COLORS = ("red", "green", "blue")


def run_result(seed=7, cubes=6):
    events, final, counts = [], {}, {c: 0 for c in COLORS}
    for i in range(cubes):
        color = COLORS[i % 3]
        counts[color] += 1
        events.append({"cube": i, "color": color, "detect_x": -0.1,
                       "y": 0.0, "vel": 0.1, "t": float(i)})
        final[f"cube_{i}_{color}"] = {"pos": [0.0, -0.165, 0.25],
                                      "in_correct_box": True}
    return {"counts": counts, "sorted": cubes, "cubes": cubes,
            "belt": 0.1, "seed": seed, "sim_time": 33.6,
            "events": events, "final": final, "verified": cubes}


def write(root, name, data):
    path = Path(root) / name
    path.write_text(data if isinstance(data, str) else json.dumps(data))
    return path


class TestSeedAndColor(unittest.TestCase):
    def test_parse_filename_seed(self):
        self.assertEqual(ar.parse_filename_seed(Path("run_result_seed7.json")), 7)
        self.assertEqual(ar.parse_filename_seed(Path("run_seed-42.json")), 42)
        self.assertEqual(ar.parse_filename_seed(Path("SEED_3.json")), 3)
        self.assertIsNone(ar.parse_filename_seed(Path("run_result.json")))

    def test_expected_color_cycling(self):
        self.assertEqual([ar.expected_color(i) for i in range(7)],
                         ["red", "green", "blue", "red", "green",
                          "blue", "red"])


class TestDiscover(unittest.TestCase):
    def test_temp_tree_and_dedup(self):
        with tempfile.TemporaryDirectory() as td:
            a = write(td, "run_result_seed7.json", run_result())
            write(td, "run_result_seed42.json", run_result(seed=42))
            write(td, "other.json", {})
            found = ar.discover_inputs([td, str(a)])
            self.assertEqual([p.name for p in found],
                             ["run_result_seed42.json",
                              "run_result_seed7.json"])


class TestAnalyze(unittest.TestCase):
    def test_valid_run(self):
        with tempfile.TemporaryDirectory() as td:
            path = write(td, "run_result_seed7.json", run_result())
            report = ar.analyze_file(path)
            self.assertTrue(report.valid, report.errors)
            self.assertEqual((report.sorted, report.verified), (6, 6))
            self.assertEqual(report.verified_percent, 100.0)

    def test_malformed_json_reported_not_crashed(self):
        with tempfile.TemporaryDirectory() as td:
            path = write(td, "run_result_seed7.json", "{not json")
            report = ar.analyze_file(path)
            self.assertFalse(report.valid)
            self.assertTrue(any("invalid JSON" in e
                                for e in report.errors))

    def test_missing_file_and_seed_mismatch(self):
        with tempfile.TemporaryDirectory() as td:
            missing = ar.analyze_file(Path(td) / "run_result_seed9.json")
            self.assertIn("file not found", missing.errors)
            path = write(td, "run_result_seed42.json", run_result(seed=7))
            report = ar.analyze_file(path)
            self.assertTrue(any("seed mismatch" in e
                                for e in report.errors))

    def test_incomplete_counts_flagged(self):
        with tempfile.TemporaryDirectory() as td:
            data = run_result()
            data["verified"] = 5
            path = write(td, "run_result_seed7.json", data)
            report = ar.analyze_file(path)
            self.assertFalse(report.valid)


class TestDuplicatesAggregate(unittest.TestCase):
    def test_duplicate_seed_and_identical_file(self):
        with tempfile.TemporaryDirectory() as td:
            a = write(td, "run_result_seed7.json", run_result())
            b = write(td, "copy_seed7.json", run_result())
            c_data = run_result()
            c_data["sim_time"] = 30.0
            c = write(td, "other_seed7.json", c_data)
            reports = [ar.analyze_file(p) for p in (a, b, c)]
            ar.mark_duplicates(reports)
            self.assertIsNotNone(reports[1].duplicate_of)
            self.assertTrue(any("duplicate seed 7" in e
                                for e in reports[0].errors))
            agg = ar.aggregate(reports)
            self.assertEqual(agg["files"], 3)
            self.assertEqual(agg["unique_files"], 2)
            self.assertEqual(agg["seeds"], [7])
            self.assertEqual(agg["cubes"], 12)
            self.assertEqual(agg["verified"], 12)


if __name__ == "__main__":
    unittest.main()
