"""Parity: torque_report.py field names vs PID.md torque anchors (#1233).

Stdlib only; AST/text parse, target code never imported/executed.
Field names are code-only; PID.md carries cap/peak/sat anchors --
pinned exactly, divergence named. Bench vs measured layers separate.
"""
import ast, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "torque_report.py")
DOC = os.path.join(ROOT, "PID.md")
CONSTANTS = {"DEFAULT_CAP": 1.40, "NEAR_CAP_FRACTION": 0.90,
             "TIME_COLUMNS": ("t", "time", "timestamp")}
JOINT_FIELDS = ["column", "samples", "saturated_samples",
 "saturation_percent", "above_cap_samples", "near_cap_samples",
 "near_cap_percent", "peak_abs", "peak_signed", "peak_time_s",
 "peak_percent_of_cap", "headroom", "min_signed", "max_signed",
 "mean", "mean_abs", "rms", "first_saturated_time_s",
 "last_saturated_time_s", "saturation_episodes",
 "longest_saturated_run_samples", "longest_saturated_run_s"]
FILE_FIELDS = ["path", "seed", "rows", "duration_s", "cap",
 "torque_columns", "joints", "torque_rows", "any_joint_saturated_rows",
 "any_joint_saturation_percent", "invalid_cells", "duplicate_of",
 "warnings"]
# code field -> exact PID.md anchor phrase (field name itself absent)
DOC_ANCHORS = {
 "DEFAULT_CAP": "hard cap 1.40 N·m",
 "peak_abs": "peak τ N·m",
 "rms": "RMS τ N·m",
 "saturation_percent": "sat %",
}

def dataclass_fields(tree, cls_name):
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == cls_name:
            return [n.target.id for n in node.body
                    if isinstance(n, ast.AnnAssign)
                    and isinstance(n.target, ast.Name)]
    return []

class TestTorqueReportFieldsPidParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SRC, encoding="utf-8").read()
        cls.doc = open(DOC, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        cls.assigns = {}
        for node in cls.tree.body:
            if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                    and isinstance(node.targets[0], ast.Name):
                try:
                    cls.assigns[node.targets[0].id] = ast.literal_eval(node.value)
                except (ValueError, SyntaxError):
                    pass

    def test_constants_exact_cap_anchor(self):
        for name, value in CONSTANTS.items():
            self.assertEqual(self.assigns.get(name), value, name)
        self.assertIn("hard cap 1.40 N·m", self.doc)
        self.assertIn("peak = cap for 1 ms at the step", self.doc)
        # near-cap threshold is code-only: 0.90 x 1.40 = 1.26, no doc anchor
        self.assertAlmostEqual(CONSTANTS["NEAR_CAP_FRACTION"]
                               * CONSTANTS["DEFAULT_CAP"], 1.26)
        self.assertNotIn("1.26", self.doc)
        self.assertNotIn("NEAR_CAP_FRACTION", self.doc)

    def test_dataclass_field_names_exact(self):
        self.assertEqual(dataclass_fields(self.tree, "JointStats"), JOINT_FIELDS)
        self.assertEqual(dataclass_fields(self.tree, "FileReport"), FILE_FIELDS)
        self.assertEqual(len(JOINT_FIELDS), 22)
        self.assertEqual(len(FILE_FIELDS), 13)

    def test_field_names_absent_from_doc_anchors_present(self):
        for name, phrase in DOC_ANCHORS.items():
            self.assertNotIn(name, self.doc, name)  # pinned divergence
            self.assertIn(phrase, self.doc, name)
        for name in JOINT_FIELDS + FILE_FIELDS:
            if "_" in name:  # snake_case field names never in doc prose
                self.assertNotIn(name, self.doc, name)

    def test_bench_table_torque_anchors(self):
        # Layer 1 bench table: peak = cap 1.40 and sat 0.03 in every row
        rows = [ln for ln in self.doc.splitlines()
                if (ln.startswith("| PD") or ln.startswith("| PID"))
                and ln.count("|") == 9]
        self.assertEqual(len(rows), 4)
        for row in rows:
            cells = [c.strip() for c in row.strip("|").split("|")]
            self.assertEqual(cells[5], "1.40", row)   # peak τ
            self.assertEqual(cells[7], "0.03", row)   # sat %
            self.assertIn(cells[6], ("0.134", "0.153"), row)  # RMS τ
        self.assertIn("kp=8, kd=0.55, ki=1.2", self.doc)
        self.assertIn("integral clamp ±0.03 caps its authority\nat 0.036 N·m",
                      self.doc)

    def test_regex_and_measured_layer_divergence(self):
        self.assertIn(r'TORQUE_RE = re.compile(r"^(?:tau|torque)_?(\d+)$"',
                      self.src)
        self.assertIn(r'SEED_RE = re.compile(r"seed[_-]?(\d+)"', self.src)
        # PID.md Layer 2 is measured seed gates; torque_report field
        # names never appear there, PD seed42 stays not claimed
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed",
                      self.doc)
        self.assertIn("control_log.csv", self.doc)
        self.assertIn("control_log*.csv", self.src)
if __name__ == "__main__":
    unittest.main()
