"""log_triage.py plain-assignment target roots vs RUNBOOK.md (#2959). Static AST/text only."""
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
    return type(e).__name__
def assigns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, total = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign):
            total += 1
            for t in n.targets:
                roots[root(t)] += 1
    return roots, total
class Assigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.total = assigns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'DEFAULT_TORQUE_CAP': 1, 'DEFAULT_CLOSURE_WARN_MM': 1, 'DEFAULT_CLOSURE_FAIL_MM': 1, 'DEFAULT_BURST_ROWS': 1, 'DEFAULT_MAX_SATURATION_PCT': 1, 'DEFAULT_STALE_GAP_FACTOR': 1, 'TORQUE_COLUMNS': 1, 'FROZEN_COLUMNS': 1, 'REQUIRED_COLUMNS': 1, 'current': 2, 'cubes': 2, 'triage': 18, 'final': 1, 'events': 1, 'frozen_rows': 1, 'breach': 2, 'saturation_runs': 1, 'deltas': 1, 'positive': 1, 'lines': 2, 'bad': 1, 'result': 2, 'taus': 1, 'times': 1, 'thresholds': 2, 'failed': 1, 'parser': 1, 'args': 1, 'value': 1, 'row_number': 1, 'previous': 1, 'gap_limit': 1, 'missed': 2, 'verdict': 1, 'pose': 1, 'directory': 1, 'clean': 1, 'warn_only': 1, 'burst': 1, 'isolated': 1, 'stale': 1, 'frozen': 1, 'seeds': 1, 'results_dir': 2, 'beside_script': 1, 'results': 1, 'payload': 1, 'reader': 1, 'fieldnames': 1, 'missing': 1, 'rows': 1, 'entry': 3}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 79)
if __name__ == "__main__":
    unittest.main()
