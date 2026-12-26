"""Unit tests for scripts/score_run.py (#228). Synthetic fixtures only."""
import os
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import score_run as sr  # noqa: E402
import scenario as sc  # noqa: E402

BOXES = {
    "red": {"x": -0.15, "y": sc.BOX_Y, "width_m": 0.105},
    "green": {"x": 0.0, "y": sc.BOX_Y, "width_m": 0.105},
    "blue": {"x": 0.15, "y": sc.BOX_Y, "width_m": 0.105},
}
CUBE = {"name": "cube_0_red", "color": "red", "size_m": 0.04}
REST_Z = sc.BOX_FLOOR_TOP_Z + 0.02


class TestClassify(unittest.TestCase):
    def test_correct_and_wrong_box(self):
        self.assertEqual(sr.classify(CUBE, [-0.15, sc.BOX_Y, REST_Z], BOXES),
                         "verified")
        self.assertEqual(sr.classify(CUBE, [0.0, sc.BOX_Y, REST_Z], BOXES),
                         "wrong_box")

    def test_inner_boundary(self):
        inner = 0.105 / 2 - sc.BOX_WALL_T
        self.assertEqual(
            sr.classify(CUBE, [-0.15 + inner, sc.BOX_Y, REST_Z], BOXES),
            "verified")
        self.assertEqual(
            sr.classify(CUBE, [-0.15 + inner + 0.01, sc.BOX_Y, 0.05], BOXES),
            "dropped")

    def test_stacked_layer_boundaries(self):
        hi = sc.BOX_FLOOR_TOP_Z + max(2.85, 3 - 0.15) * 0.04
        self.assertEqual(sr.classify(CUBE, [-0.15, sc.BOX_Y, hi], BOXES),
                         "verified")
        self.assertEqual(
            sr.classify(CUBE, [-0.15, sc.BOX_Y, hi + 0.01], BOXES),
            "stacked_out_of_bounds")
        lo = sc.BOX_FLOOR_TOP_Z - 0.016
        self.assertEqual(
            sr.classify(CUBE, [-0.15, sc.BOX_Y, lo - 0.01], BOXES),
            "stacked_out_of_bounds")

    def test_outside_missing_and_belt(self):
        self.assertEqual(sr.classify(CUBE, None, BOXES), "missing_pose")
        belt_z = sc.BELT_TOP_Z + 0.02
        self.assertEqual(sr.classify(CUBE, [0.3, 0.0, belt_z], BOXES),
                         "missed_pick")
        self.assertEqual(sr.classify(CUBE, [0.3, 0.3, 0.05], BOXES),
                         "dropped")


class TestScore(unittest.TestCase):
    def manifest(self):
        stream = [{"name": f"cube_{i}_{c}", "color": c, "size_m": 0.04}
                  for i, c in enumerate(("red", "green", "blue"))]
        return {"boxes": BOXES, "stream": stream}

    def test_score_counts_and_missing_log(self):
        summary = {"sim_time": 30.0, "final": {
            "cube_0_red": {"pos": [-0.15, sc.BOX_Y, REST_Z]},
            "cube_1_green": {"pos": [-0.15, sc.BOX_Y, REST_Z]},
            # cube_2_blue missing entirely
        }}
        result = sr.score(summary, self.manifest(),
                          control_log="/nonexistent/control_log.csv")
        self.assertEqual(result["cubes"], 3)
        self.assertEqual(result["verified"], 1)
        self.assertEqual(result["failures"],
                         {"missing_pose": 1, "wrong_box": 1})
        self.assertIsNone(result["torque_saturation_pct"])
        self.assertIsNone(result["closure_error_mm"])
        self.assertEqual(result["cycle_s_per_cube"], 10.0)

    def test_control_log_metrics_missing(self):
        self.assertEqual(sr.control_log_metrics(None), (None, None))
        self.assertEqual(sr.control_log_metrics("/nope.csv"), (None, None))


if __name__ == "__main__":
    unittest.main()
