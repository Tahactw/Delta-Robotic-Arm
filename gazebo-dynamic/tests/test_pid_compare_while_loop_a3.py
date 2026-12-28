"""Static parity: pid_compare.py while-loop count/test roots vs PID.md anchors.

AST/text only; target is never imported or executed. Agent 3.
"""
import ast
import re
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "scripts" / "pid_compare.py"
DOC = HERE.parent / "PID.md"


def _root(node):
    while isinstance(node, (ast.Attribute, ast.Subscript, ast.Call)):
        node = node.value if isinstance(node, (ast.Attribute, ast.Subscript)) else node.func
    return node.id if isinstance(node, ast.Name) else None


def _whiles():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return sorted(
        (n for n in ast.walk(tree) if isinstance(n, ast.While)),
        key=lambda n: (n.lineno, n.col_offset),
    )


class WhileLoopParityTest(unittest.TestCase):
    def test_exact_while_count(self):
        self.assertEqual(len(_whiles()), 0)

    def test_exact_test_roots(self):
        self.assertEqual([_root(w.test) for w in _whiles()], [])
        self.assertEqual({ _root(w.test) for w in _whiles() }, set())

    def test_no_while_orelse(self):
        self.assertEqual([len(w.orelse) for w in _whiles()], [])

    def test_documented_while_loop_anchors_empty(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(len(re.findall(r"while-loop", doc, re.I)), 0)
        self.assertEqual(len(re.findall(r"while loop", doc, re.I)), 0)
        self.assertNotIn("pid-compare while-loop", doc.lower())
        self.assertEqual(len(re.findall(r"\bwhile\b", doc, re.I)), 1)

    def test_doc_value_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        for token in ['kp=8', 'kd=0.55', 'ki=1.2', '1.40', '±0.03']:
            self.assertIn(token, doc)


if __name__ == "__main__":
    unittest.main()
