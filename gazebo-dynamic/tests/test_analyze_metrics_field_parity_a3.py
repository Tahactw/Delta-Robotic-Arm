"""Static parity: analyze_results.py vs metrics_report.py field names (#1202).

AST/text only; neither target module is imported or executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "scripts" / "analyze_results.py"
M = ROOT / "scripts" / "metrics_report.py"


def tree(p):
    return ast.parse(p.read_text(encoding="utf-8"))


def const(p, name):
    for n in tree(p).body:
        if isinstance(n, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == name for t in n.targets
        ):
            return ast.literal_eval(n.value)
    raise AssertionError(name)


def classes(p):
    out = {}
    for n in tree(p).body:
        if isinstance(n, ast.ClassDef):
            out[n.name] = [
                s.target.id
                for s in n.body
                if isinstance(s, ast.AnnAssign) and isinstance(s.target, ast.Name)
            ]
    return out


def aggregate_keys(p):
    for n in tree(p).body:
        if isinstance(n, ast.FunctionDef) and n.name == "aggregate":
            for s in ast.walk(n):
                if isinstance(s, ast.Dict) and s.keys and all(
                    isinstance(k, ast.Constant) for k in s.keys
                ):
                    return [k.value for k in s.keys]
    raise AssertionError("aggregate")


class AnalyzeMetricsFieldParityA3(unittest.TestCase):
    def test_analyze_required_event_final_fields_exact(self):
        self.assertEqual(
            const(A, "REQUIRED_FIELDS"),
            ("counts", "sorted", "cubes", "belt", "seed", "sim_time",
             "events", "final", "verified"),
        )
        self.assertEqual(const(A, "EXPECTED_COLORS"), ("red", "green", "blue"))
        self.assertEqual(
            const(A, "EVENT_FIELDS"),
            ("cube", "color", "detect_x", "y", "vel", "t"),
        )
        self.assertEqual(const(A, "FINAL_FIELDS"), ("pos", "in_correct_box"))

    def test_file_report_fields_exact_and_shared_subset(self):
        a = classes(A)["FileReport"]
        m = classes(M)["FileReport"]
        self.assertEqual(
            a,
            ["path", "seed", "filename_seed", "cubes", "sorted", "verified",
             "verified_percent", "counts", "events", "final_entries",
             "final_in_correct_box", "belt", "sim_time", "duplicate_of",
             "errors", "warnings"],
        )
        self.assertEqual(
            m,
            ["path", "seed", "rows", "duration_s", "torque_limit",
             "torque_columns", "torque_by_joint", "torque_rows",
             "torque_saturated_rows", "torque_saturation_percent",
             "torque_peak_abs", "closure_column", "closure_unit", "closure",
             "tracking", "invalid_cells", "duplicate_of", "warnings"],
        )
        # Only identity/bookkeeping names are shared; metric names diverge.
        self.assertEqual(
            [x for x in a if x in m], ["path", "seed", "duplicate_of", "warnings"]
        )

    def test_metrics_dataclasses_and_torque_cap(self):
        c = classes(M)
        self.assertEqual(
            c["SeriesStats"], ["count", "mean", "mean_abs", "rms", "max", "max_abs"]
        )
        self.assertEqual(
            c["TorqueStats"],
            ["column", "samples", "saturated_samples", "saturation_percent",
             "peak_abs"],
        )
        self.assertEqual(const(M, "DEFAULT_TORQUE_LIMIT"), 1.40)
        closure = const(M, "CLOSURE_COLUMNS")
        self.assertEqual(closure[0], ("closure_mm", "mm", 1.0))
        self.assertEqual(len(closure), 11)

    def test_aggregate_keys_exact_and_overlap(self):
        a = aggregate_keys(A)
        m = aggregate_keys(M)
        self.assertEqual(
            a,
            ["files", "unique_files", "valid_files", "invalid_files", "seeds",
             "cubes", "sorted", "verified", "verified_percent"],
        )
        self.assertEqual(
            m,
            ["files", "unique_files", "rows", "torque_rows",
             "torque_saturated_rows", "torque_saturation_percent",
             "closure_count", "closure_mean", "closure_max"],
        )
        self.assertEqual([x for x in a if x in m], ["files", "unique_files"])

    def test_seed_regex_shared_and_percent_naming_divergence(self):
        for p in (A, M):
            self.assertIn(r'SEED_RE = re.compile(r"seed[_-]?(\d+)"', p.read_text())
        a, m = A.read_text(), M.read_text()
        # analyze names its rate verified_percent; metrics uses
        # torque_saturation_percent / saturation_percent. No shared metric.
        self.assertIn('"verified_percent"', a)
        self.assertNotIn("verified_percent", m)
        self.assertIn('"torque_saturation_percent"', m)
        self.assertNotIn("torque_saturation_percent", a)
        self.assertIsNone(re.search(r"\bclosure_mm\b", a))
        self.assertIsNone(re.search(r"\bin_correct_box\b", m))


if __name__ == "__main__":
    unittest.main()
