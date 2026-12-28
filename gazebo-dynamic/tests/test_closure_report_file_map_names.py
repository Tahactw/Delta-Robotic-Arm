"""closure_report.py name reference counts/contexts vs FILE_MAP.md (#2661). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.refs, Counter({'COLUMN': 6, 'float': 11, 'dict': 3, 'str': 12, 'int': 4, 'ordered': 8, 'rank': 5, 'low': 5, 'high': 3, 'match': 3, 'values': 16, 'list': 7, 'digest': 7, 'thresholds': 6, 'header': 3, 't': 7, 'digests': 3, 'worst': 6, 'path': 15, 'paths': 4, 'seen': 4, 'stats': 15, 'here': 2, 'pattern': 2, 'parser': 6, 'args': 5, '__name__': 1, 'sorted': 3, 'handle': 4, 'reader': 5, 'row': 2, 'chunk': 2, 'print': 10, 'line': 3, 'fail_mm': 5, 'summarize': 2, 'argv': 1, 'ValueError': 4, 'len': 4, 'pct': 1, 'math': 2, 'percentile': 1, 'max': 2, 're': 1, 'open': 2, 'raw': 3, 'hashlib': 1, 'iter': 1, 'warn_mm': 1, 'read_closure': 1, 'count': 3, 'file_digest': 1, 'abs': 3, 'seed_label': 3, '__file__': 1, 'argparse': 1, '__doc__': 1, 'self_test': 1, 'default_paths': 1, 'report': 1, 'OSError': 1, 'sys': 3, 'main': 1, 'sum': 2, 'csv': 1, 'os': 8, 'glob': 1, 'v': 2, 'exc': 1, 'format': 1}))
        self.assertEqual(self.ctx, Counter({'Store': 40, 'Load': 227}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.refs.values()), 267)
if __name__ == "__main__":
    unittest.main()
