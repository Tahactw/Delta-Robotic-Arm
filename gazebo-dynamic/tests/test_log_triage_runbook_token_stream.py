"""log_triage.py syntax node stream vs RUNBOOK.md (#3472). Static AST/text only.

AST node-type counts are used instead of raw tokenize stream counts:
tokenize splits f-strings from Python 3.12, so raw totals differ
by interpreter version.
"""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class TokenStream(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.counts = Counter(type(x).__name__ for x in ast.walk(tree))
        cls.total = sum(cls.counts.values())
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'Module': 1, 'Expr': 58, 'ImportFrom': 4, 'Import': 7, 'Assign': 79, 'ClassDef': 3, 'FunctionDef': 15, 'If': 26, 'Constant': 372, 'alias': 14, 'Name': 786, 'Tuple': 39, 'BinOp': 49, 'AnnAssign': 31, 'Call': 201, 'arguments': 15, 'Try': 5, 'Return': 13, 'For': 8, 'Subscript': 33, 'With': 2, 'Compare': 46, 'Store': 160, 'Load': 898, 'Add': 22, 'keyword': 50, 'arg': 32, 'ExceptHandler': 5, 'UnaryOp': 12, 'Raise': 14, 'List': 22, 'Attribute': 178, 'ListComp': 9, 'IfExp': 14, 'BoolOp': 14, 'Dict': 3, 'withitem': 2, 'Eq': 25, 'Not': 12, 'AugAssign': 2, 'GeneratorExp': 11, 'comprehension': 21, 'Div': 6, 'Or': 4, 'JoinedStr': 48, 'Mult': 17, 'DictComp': 1, 'Gt': 6, 'Lt': 2, 'Sub': 6, 'And': 10, 'FormattedValue': 76, 'IsNot': 4, 'Is': 2, 'LtE': 2, 'GtE': 2, 'Slice': 1, 'In': 2, 'NotIn': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 3503)
if __name__ == "__main__":
    unittest.main()
