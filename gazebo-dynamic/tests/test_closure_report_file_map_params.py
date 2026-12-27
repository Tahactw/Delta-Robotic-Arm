"""closure_report.py function parameters vs FILE_MAP.md (#1354).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def signatures():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: [a.arg for a in n.args.args]
            for n in tree.body if isinstance(n, ast.FunctionDef)}


class ClosureParams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sigs = signatures()
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_signatures_exact(self):
        self.assertEqual(self.sigs["percentile"], ["values", "pct"])
        self.assertEqual(self.sigs["summarize"],
                         ["values", "thresholds"])
        self.assertEqual(self.sigs["seed_label"], ["path"])
        self.assertEqual(self.sigs["read_closure"], ["path"])
        self.assertEqual(self.sigs["report"],
                         ["paths", "warn_mm", "fail_mm"])
        self.assertEqual(self.sigs["default_paths"], [])

    def test_file_map_anchors(self):
        for rel in ("results/control_log_seed7.csv",
                    "results/control_log_seed42.csv"):
            self.assertIn(rel, self.file_map)

    def test_param_names_absent_from_file_map(self):
        for name in ("warn_mm", "fail_mm", "seed_label",
                     "closure_report"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
