"""Static parity: smoothness_report.py columns/thresholds vs control_log_seed7.csv header (#943).
Stdlib only; header row only, never imports/executes target code."""
import ast, csv, re, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "smoothness_report.py"
LOG = ROOT / "results" / "control_log_seed7.csv"

def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) \
                and node.targets[0].id.isupper():
            try: out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError): pass
    return out

class SmoothnessSeed7Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        with LOG.open(newline="", encoding="utf-8") as fh:
            cls.header = next(csv.reader(fh))
    def test_header_exact(self):
        self.assertEqual(self.header, ["t","q0","q1","q2","tau0","tau1","tau2",
                                       "px","py","pz","suction","serr","closure_mm"])
    def test_time_column_resolution(self):
        self.assertEqual(self.consts["TIME_COLUMNS"], ("t", "time", "timestamp"))
        present = [c for c in self.consts["TIME_COLUMNS"] if c in self.header]
        self.assertEqual(present, ["t"])  # time/timestamp absent: exact divergence
    def test_joint_and_torque_columns_match_script_patterns(self):
        joint = re.compile(r"^(?:q|joint)_?(\d+)$", re.IGNORECASE)
        torque = re.compile(r"^(?:tau|torque)_?(\d+)$", re.IGNORECASE)
        self.assertEqual([c for c in self.header if joint.match(c)], ["q0","q1","q2"])
        self.assertEqual([c for c in self.header if torque.match(c)], ["tau0","tau1","tau2"])
    def test_unused_header_columns_exact(self):
        used = {"t","q0","q1","q2","tau0","tau1","tau2"}
        self.assertEqual([c for c in self.header if c not in used],
                         ["px","py","pz","suction","serr","closure_mm"])
    def test_threshold_constants(self):
        c = self.consts
        self.assertEqual(c["DEFAULT_CAP"], 1.40)
        self.assertEqual(c["DEFAULT_NEAR_CAP_FRACTION"], 0.95)
        self.assertEqual(c["DEFAULT_MAX_GAP_S"], 0.1)
        self.assertEqual(c["DEFAULT_MAX_VEL_P95"], 3.0)
        self.assertEqual(c["DEFAULT_MAX_JERK_P95"], 7500.0)
        self.assertEqual(c["DEFAULT_MAX_SIGN_CHANGES_PER_MIN"], 300.0)
if __name__ == "__main__":
    unittest.main()
