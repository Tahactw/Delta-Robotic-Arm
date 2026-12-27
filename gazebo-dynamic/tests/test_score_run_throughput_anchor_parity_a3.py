"""Static parity: score_run.py metric names vs THROUGHPUT.md anchors (#1203).

AST/text only; score_run.py is not imported or executed. Measured anchors
in the doc are Dash's gate record, not re-measured here.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "scripts" / "score_run.py"
D = ROOT / "THROUGHPUT.md"


def func_dict_keys(name):
    for n in ast.parse(S.read_text()).body:
        if isinstance(n, ast.FunctionDef) and n.name == name:
            for s in ast.walk(n):
                if isinstance(s, ast.Return) and isinstance(s.value, ast.Dict):
                    return [k.value for k in s.value.keys]
    raise AssertionError(name)


class ScoreRunThroughputAnchorParityA3(unittest.TestCase):
    def test_score_output_metric_names_exact(self):
        self.assertEqual(
            func_dict_keys("score"),
            ["cubes", "verified", "verified_pct", "failures", "sim_time_s",
             "cycle_s_per_cube", "torque_saturation_pct", "closure_error_mm",
             "per_cube"],
        )

    def test_failure_classes_exact(self):
        text = S.read_text()
        for cls in ("verified", "wrong_box", "missed_pick", "dropped",
                    "stacked_out_of_bounds", "missing_pose"):
            self.assertIn(f'"{cls}"', text)
        doc = D.read_text()
        # Doc names only some classes in prose; pin that divergence.
        self.assertIn("dropped", doc)
        self.assertIn("missed_pick", doc)
        self.assertNotIn("stacked_out_of_bounds", doc)
        self.assertNotIn("missing_pose", doc)

    def test_doc_measured_anchors_exact(self):
        doc = D.read_text()
        for anchor in ("12/12 verified", "cycle 10.36 s/cube",
                       "saturation 0.79%", "100 mm/s belt, 50 g",
                       "arrival gap 11.0 s, 12 cubes, 3 colours",
                       "measured effective\ncycle 8.73 s", "6.9 cubes/min"):
            self.assertIn(anchor, doc)
        # Withdrawn point stays withdrawn in the doc.
        self.assertIn("13.0 cubes/min claim are withdrawn", doc)
        self.assertIn("verified 1/20", doc)

    def test_score_thresholds_vs_doc_anchors(self):
        text = S.read_text()
        # Saturation threshold just under the 1.40 cap; closure in mm.
        self.assertIn(">= 1.399", text)
        self.assertIn('row["closure_mm"]', text)
        self.assertIn('"torque_saturation_pct"', text)
        self.assertIn('"closure_error_mm"', text)
        doc = D.read_text()
        # Doc phrases saturation/closure in prose, not score key names.
        self.assertIn("torque\nsaturation % and closure error", doc)
        self.assertNotIn("torque_saturation_pct", doc)
        self.assertNotIn("closure_error_mm", doc)
        self.assertNotIn("cycle_s_per_cube", doc)

    def test_input_names_and_geometry_divergence(self):
        text, doc = S.read_text(), D.read_text()
        self.assertIn('summary.get("final", {})', text)
        self.assertIn('summary.get("sim_time")', text)
        self.assertIn('"sim_time_s": sim_time', text)  # renamed on output
        for lit in ("abs(y) < 0.10", "< 0.02", "max(2.85, layers - 0.15)",
                    "- 0.016"):
            self.assertIn(lit, text)
        # Doc's legacy scoring bounds are prose anchors, not score literals.
        self.assertIn("0.21 < z < 0.34", doc)
        # Same bound appears only in score_run's docstring, not as code.
        self.assertIn("(0.21 < z < 0.34 at the default 40 mm size)", text)
        self.assertIsNone(re.search(r"\bverified_pct\b", doc))


if __name__ == "__main__":
    unittest.main()
