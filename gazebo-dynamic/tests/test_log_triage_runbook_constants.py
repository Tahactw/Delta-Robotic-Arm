"""log_triage.py constant literal value types vs RUNBOOK.md (#2809). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(type(n.value).__name__ for n in ast.walk(tree)
                   if isinstance(n, ast.Constant))
class Constants(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.types = constants()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_types_exact(self):
        self.assertEqual(self.types, Counter({'str': 234, 'float': 34, 'int': 76, 'NoneType': 24, 'bool': 4}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.types.values()), 372)
if __name__ == "__main__":
    unittest.main()
