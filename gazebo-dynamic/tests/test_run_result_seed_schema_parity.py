"""run_result seed7 vs seed42 schema parity (#811). JSON read only."""
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "gazebo-dynamic" / "results"
EXPECTED_KEYS = {"belt", "counts", "cubes", "events", "final", "seed",
                 "sim_time", "sorted", "verified"}


class SeedSchemaParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = {}
        for seed in (7, 42):
            cls.data[seed] = json.loads(
                (RESULTS / f"run_result_seed{seed}.json")
                .read_text(encoding="utf-8"))

    def test_identical_top_level_key_sets(self):
        for seed, d in self.data.items():
            self.assertEqual(set(d), EXPECTED_KEYS, f"seed{seed}")
        self.assertEqual(set(self.data[7]), set(self.data[42]))

    def test_seed_values(self):
        self.assertEqual(self.data[7]["seed"], 7)
        self.assertEqual(self.data[42]["seed"], 42)

    def test_counts_consistent_within_each_file(self):
        for seed, d in self.data.items():
            self.assertEqual(d["sorted"], d["cubes"], f"seed{seed}")
            self.assertEqual(d["verified"], d["cubes"], f"seed{seed}")
            self.assertEqual(sum(d["counts"].values()), d["cubes"])
            self.assertEqual(len(d["events"]), d["cubes"])
            self.assertEqual(len(d["final"]), d["cubes"])
            self.assertEqual(
                sum(1 for v in d["final"].values() if v["in_correct_box"]),
                d["verified"])

    def test_finite_sim_time_and_belt(self):
        for seed, d in self.data.items():
            self.assertTrue(math.isfinite(d["sim_time"]), f"seed{seed}")
            self.assertGreater(d["sim_time"], 0)
            self.assertTrue(math.isfinite(d["belt"]))


if __name__ == "__main__":
    unittest.main()
