"""Exact static contract for run_result_seed7.json (#782).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static JSON read only, no simulation.
"""
import hashlib
import json
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "results" / "run_result_seed7.json"


class TestRunResultSeed7ExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.obj = json.loads(cls.data.decode("utf-8"))

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 1997)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "d73dda2bb8fd855cff14873364be7f2fded5d5edc05e01c7f4c13c6870ac882d")

    def test_structured_pins(self):
        self.assertEqual(len(self.data.decode("utf-8").splitlines()), 113)
        self.assertEqual(list(self.obj.keys()), [
            "counts", "sorted", "cubes", "belt", "seed", "sim_time",
            "events", "final", "verified"])
        self.assertEqual(self.obj["counts"],
                         {"red": 2, "green": 2, "blue": 2})
        self.assertEqual(
            (self.obj["sorted"], self.obj["cubes"], self.obj["belt"],
             self.obj["seed"], self.obj["verified"]), (6, 6, 0.1, 7, 6))
        self.assertEqual(
            [(e["cube"], e["color"]) for e in self.obj["events"]],
            [(0, "red"), (1, "green"), (2, "blue"),
             (3, "red"), (4, "green"), (5, "blue")])
        self.assertEqual(list(self.obj["final"].keys()), [
            "cube_0_red", "cube_1_green", "cube_2_blue",
            "cube_3_red", "cube_4_green", "cube_5_blue"])
        self.assertTrue(all(v["in_correct_box"]
                            for v in self.obj["final"].values()))


if __name__ == "__main__":
    unittest.main()
