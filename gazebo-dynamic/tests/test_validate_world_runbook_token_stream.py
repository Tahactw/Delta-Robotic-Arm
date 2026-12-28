"""validate_world.py syntax node stream vs RUNBOOK.md (#3473). Static AST/text only.

AST node-type counts are used instead of raw tokenize stream counts:
tokenize splits f-strings from Python 3.12, so raw totals differ
by interpreter version.
"""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class TokenStream(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.counts = Counter(type(x).__name__ for x in ast.walk(tree))
        cls.total = sum(cls.counts.values())
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'Module': 1, 'Expr': 78, 'ImportFrom': 6, 'Import': 8, 'Assign': 93, 'AnnAssign': 31, 'ClassDef': 3, 'FunctionDef': 17, 'If': 67, 'Constant': 494, 'alias': 20, 'Name': 1035, 'Set': 63, 'Subscript': 52, 'Dict': 6, 'Call': 303, 'arguments': 18, 'For': 29, 'Return': 30, 'While': 1, 'Try': 7, 'Attribute': 295, 'Compare': 78, 'Raise': 1, 'Store': 201, 'Tuple': 24, 'Load': 1233, 'arg': 30, 'List': 19, 'UnaryOp': 16, 'ExceptHandler': 7, 'BoolOp': 42, 'GeneratorExp': 23, 'ListComp': 5, 'IfExp': 10, 'Eq': 26, 'keyword': 24, 'BinOp': 33, 'Break': 1, 'IsNot': 17, 'AugAssign': 2, 'Not': 15, 'In': 14, 'NotEq': 2, 'And': 27, 'comprehension': 31, 'SetComp': 2, 'Continue': 10, 'JoinedStr': 38, 'NotIn': 9, 'Div': 31, 'Add': 2, 'Starred': 9, 'Slice': 4, 'Or': 15, 'Is': 3, 'Lambda': 1, 'Gt': 3, 'BitOr': 2, 'FormattedValue': 80, 'USub': 1, 'LtE': 2, 'Lt': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 4752)
if __name__ == "__main__":
    unittest.main()
