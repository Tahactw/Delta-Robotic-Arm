"""log_triage.py annotated-assignment targets vs RUNBOOK.md (#2419). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def annassigns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.target) for n in ast.walk(tree)
                   if isinstance(n, ast.AnnAssign))
class AnnAssigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = annassigns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_targets_exact(self):
        self.assertEqual(self.targets, Counter({'seed': 1, 'rows': 1, 'missed_pick': 1, 'unsorted': 1, 'final_outside_box': 1, 'missing_events': 1, 'closure_max_mm': 1, 'closure_warn_rows': 1, 'closure_breach_rows': 1, 'closure_breach_episodes': 1, 'saturated_rows': 1, 'saturation_pct': 1, 'saturation_max_run': 1, 'saturation_bursts': 1, 'stale_nonincreasing_t': 1, 'stale_gaps': 1, 'stale_frozen_rows': 1, 'anomalies': 2, 'torque_cap': 1, 'closure_warn_mm': 1, 'closure_fail_mm': 1, 'burst_rows': 1, 'max_saturation_pct': 1, 'stale_gap_factor': 1, 'lengths': 1, 'times': 1, 'closure': 1, 'saturated': 1, 'previous': 1, 'checks': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 31)
if __name__ == "__main__":
    unittest.main()
