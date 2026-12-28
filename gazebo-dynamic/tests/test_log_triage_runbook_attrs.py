"""log_triage.py attribute access roots vs RUNBOOK.md (#2629). Static AST/text only."""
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
def attrs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Attribute))
class Attrs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = attrs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'triage': 23, 'args': 11, 'result': 4, 'r': 28, 'lines': 4, "'\\n'": 2, 'directory': 2, 'argparse': 1, 'parser': 11, 'sys': 2, 'self': 12, 'math': 2, 'lengths': 2, 'path': 4, 'json': 4, 'csv': 2, 'times': 1, 'closure': 1, 'saturated': 1, 'thresholds': 13, 'anomalies': 4, 'checks': 1, 'tempfile': 1, 'Path': 3, 'str': 1, 'reader': 1, 'statistics': 1, 'clean': 2, 'beside_script': 1, 'payload': 1, 'row': 4, "', '": 4, 'warn_only': 2, 'missed': 3, 'breach': 3, 'burst': 3, 'isolated': 3, 'stale': 2, 'frozen': 2, 'raw': 1, 'part': 1, '__doc__': 1, 'final': 1, 'entry': 1, 'previous': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 178)
if __name__ == "__main__":
    unittest.main()
