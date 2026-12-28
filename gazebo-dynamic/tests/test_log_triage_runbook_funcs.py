"""log_triage.py function definition kinds/names vs RUNBOOK.md (#2599). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def funcs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            kinds[type(n).__name__] += 1
            names[n.name] += 1
    return names, kinds
class Funcs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.names, cls.kinds = funcs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_names_exact(self):
        self.assertEqual(self.names, Counter({'_parse_finite': 1, '_runs': 1, 'triage_result_json': 1, 'triage_control_log': 1, 'classify': 1, 'triage_seed': 1, 'render_text': 1, '_write_fixture': 1, 'self_test': 1, 'parse_seeds': 1, 'main': 1, 'stale_rows': 1, 'validate': 1, 'check': 1, 'outcome': 1}))
        self.assertEqual(self.kinds, Counter({'FunctionDef': 15}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.names.values()), 15)
if __name__ == "__main__":
    unittest.main()
