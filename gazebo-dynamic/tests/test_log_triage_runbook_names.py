"""log_triage.py name reference counts/contexts vs RUNBOOK.md (#2659). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def names():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    refs, ctx = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Name):
            refs[n.id] += 1
            ctx[type(n.ctx).__name__] += 1
    return refs, ctx
class Names(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.refs, cls.ctx = names()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_refs_exact(self):
        self.assertEqual(self.refs, Counter({'DEFAULT_TORQUE_CAP': 3, 'DEFAULT_CLOSURE_WARN_MM': 3, 'DEFAULT_CLOSURE_FAIL_MM': 3, 'DEFAULT_BURST_ROWS': 3, 'DEFAULT_MAX_SATURATION_PCT': 3, 'DEFAULT_STALE_GAP_FACTOR': 3, 'TORQUE_COLUMNS': 3, 'FROZEN_COLUMNS': 2, 'REQUIRED_COLUMNS': 2, 'Exception': 1, 'dataclass': 2, 'float': 20, 'SeedTriage': 8, 'str': 26, 'int': 29, 'seed': 9, 'rows': 6, 'missed_pick': 1, 'unsorted': 1, 'final_outside_box': 1, 'missing_events': 1, 'closure_max_mm': 1, 'closure_warn_rows': 1, 'closure_breach_rows': 1, 'closure_breach_episodes': 1, 'saturated_rows': 1, 'saturation_pct': 1, 'saturation_max_run': 1, 'saturation_bursts': 1, 'stale_nonincreasing_t': 1, 'stale_gaps': 1, 'stale_frozen_rows': 1, 'anomalies': 7, 'property': 1, 'torque_cap': 1, 'closure_warn_mm': 1, 'closure_fail_mm': 1, 'burst_rows': 1, 'max_saturation_pct': 1, 'stale_gap_factor': 1, 'value': 7, 'lengths': 4, 'current': 7, 'flag': 2, 'flags': 1, 'list': 12, 'key': 4, 'final': 3, 'events': 3, 'times': 8, 'closure': 8, 'saturated': 4, 'frozen_rows': 3, 'previous': 4, 'breach': 8, 'saturation_runs': 4, 'deltas': 4, 'positive': 3, 'triage': 28, 'lines': 8, 'r': 35, 'results': 6, 'bad': 3, 'cubes': 7, 'result': 11, 'taus': 4, 'checks': 6, 'thresholds': 20, 'failed': 3, 'seeds': 3, 'parser': 12, 'args': 12, '__name__': 1, 'Optional': 9, 'field': 1, 'object': 1, 'Path': 9, 'sorted_count': 2, 'verified': 6, 'max': 5, 'isinstance': 5, 'dict': 4, 'Thresholds': 6, 'bool': 5, 'index': 2, 'row': 7, 'enumerate': 2, 'row_number': 6, 'len': 9, 'sum': 7, '_runs': 2, 'd': 7, 'gap_limit': 2, 'triage_result_json': 1, 'triage_control_log': 1, 'classify': 1, 'missed': 7, 'verdict': 2, 'i': 13, 'pose': 5, 'tmp': 2, 'directory': 13, 'clean': 3, 'warn_only': 4, 'burst': 5, 'isolated': 5, 'stale': 4, 'frozen': 5, 'c': 13, 'name': 5, 'ok': 4, 'detail': 3, 'print': 5, 'ValueError': 2, 'argv': 1, 'results_dir': 5, 'beside_script': 3, 'DataError': 15, 'payload': 3, 'TypeError': 1, 'Sequence': 6, 'OSError': 2, 'UnicodeDecodeError': 2, 'handle': 2, 'reader': 3, 'fieldnames': 3, 'missing': 3, 'v': 4, 'b': 2, 'a': 2, 'tuple': 4, 't': 2, 'cl': 2, 'tau': 2, 'zip': 2, 'outcome': 8, 'check': 13, '_write_fixture': 4, 'argparse': 1, 'self_test': 1, 'entry': 7, 'any': 2, 'sys': 2, 'main': 6, 'self': 12, 'math': 2, 'path': 16, 'json': 4, 'csv': 2, '_parse_finite': 3, 'all': 1, 'tempfile': 1, 'triage_seed': 2, 'part': 3, 'asdict': 1, 'render_text': 1, 'column': 2, 'raw': 5, 'statistics': 1, 'range': 5, 'kwargs': 1, 'parse_seeds': 1, 'exc': 3, '__doc__': 1, 'abs': 1, 'map': 1, '__file__': 1}))
        self.assertEqual(self.ctx, Counter({'Store': 134, 'Load': 652}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.refs.values()), 786)
if __name__ == "__main__":
    unittest.main()
