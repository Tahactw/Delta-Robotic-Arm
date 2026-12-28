"""closure_report.py syntax node stream vs FILE_MAP.md (#3474). Static AST/text only.

AST node-type counts are used instead of raw tokenize stream counts:
tokenize splits f-strings from Python 3.12, so raw totals differ
by interpreter version.
"""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class TokenStream(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.counts = Counter(type(x).__name__ for x in ast.walk(tree))
        cls.total = sum(cls.counts.values())
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'Module': 1, 'Expr': 19, 'ImportFrom': 1, 'Import': 8, 'Assign': 27, 'FunctionDef': 9, 'If': 11, 'Constant': 146, 'alias': 9, 'Name': 267, 'arguments': 10, 'Return': 15, 'With': 2, 'Subscript': 31, 'For': 6, 'AnnAssign': 2, 'Assert': 7, 'Try': 1, 'Compare': 15, 'Store': 43, 'arg': 11, 'UnaryOp': 3, 'Raise': 3, 'Call': 74, 'BinOp': 16, 'Load': 308, 'Dict': 4, 'IfExp': 1, 'withitem': 2, 'JoinedStr': 31, 'AugAssign': 2, 'Tuple': 4, 'List': 3, 'Attribute': 46, 'BoolOp': 3, 'ExceptHandler': 1, 'Eq': 7, 'Not': 3, 'Mult': 3, 'Add': 5, 'DictComp': 1, 'Set': 1, 'FormattedValue': 31, 'Gt': 2, 'Lt': 3, 'keyword': 12, 'Or': 3, 'Div': 3, 'Sub': 6, 'comprehension': 2, 'Lambda': 1, 'In': 1, 'BitOr': 1, 'GeneratorExp': 1, 'Is': 1, 'NotIn': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 1230)
if __name__ == "__main__":
    unittest.main()
