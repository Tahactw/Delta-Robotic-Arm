"""log_triage.py numeric literal values vs RUNBOOK.md (#2989). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def numerics():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(repr(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, (int, float))
                   and not isinstance(n.value, bool))
class Numerics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.values = numerics()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_values_exact(self):
        self.assertEqual(self.values, Counter({'1.4': 4, '1.0': 1, '3.0': 2, '5': 2, '5.0': 1, '0': 24, '0.0': 2, '6': 4, '7': 2, '20': 3, '1': 19, '2': 10, '100.0': 1, '0.2': 8, '0.1': 4, '0.001': 1, '4': 1, '0.011': 3, '3': 1, '100': 2, '19': 1, '2.0': 1, '3.5': 1, '3.6': 1, '4.0': 1, '15': 1, '94': 1, '74': 1, '18': 1, '1e-09': 1, '0.5': 2, '24': 1, '9': 1, '10': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.values.values()), 110)
if __name__ == "__main__":
    unittest.main()
