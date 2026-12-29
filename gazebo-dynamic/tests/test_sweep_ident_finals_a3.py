"""Static identifier-final contract for sweep.py (issue #3921).

Stdlib-only AST/text test: the target is parsed, never imported or
executed. Identifiers are every occurrence of ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name and ast.Attribute.attr
(Python 3.12 AST); final = last character of the identifier.
No identifier-final anchors exist in THROUGHPUT.md (code-only divergence,
pinned below); documented anchors are pinned separately so the
analytic/measured layers stay distinct. Torque cap 1.40 N\u00b7m.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sweep.py"
DOC = ROOT / "THROUGHPUT.md"


def identifiers():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    ids = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            ids.append(node.id)
        elif isinstance(node, ast.arg):
            ids.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            ids.append(node.name)
        elif isinstance(node, ast.Attribute):
            ids.append(node.attr)
    return ids


class IdentFinalsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = identifiers()
        cls.occ = collections.Counter(i[-1] for i in cls.ids)
        cls.dist = collections.Counter(i[-1] for i in set(cls.ids))
        cls.doc = DOC.read_text(encoding="utf-8")

    def test_totals(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(set(self.ids)), 102)
        self.assertEqual(len(self.occ), 24)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.isupper()), 20)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.islower()), 390)
        self.assertEqual(self.occ["_"], 5)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.isdigit()), 0)

    def test_occurrence_distribution(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'E': 1, 'G': 3, 'R': 2, 'S': 5, 'T': 9, '_': 5, 'b': 2, 'c': 11, 'd': 21, 'e': 23, 'g': 7, 'h': 26, 'k': 4, 'm': 2, 'n': 23, 'o': 5, 'p': 26, 'r': 43, 's': 102, 't': 68, 'v': 12, 'w': 12, 'x': 1, 'y': 2})
        top5 = sorted(self.occ.items(), key=lambda x: (-x[1], x[0]))[:5]
        self.assertEqual(top5, [('s', 102), ('t', 68), ('r', 43), ('h', 26), ('p', 26)])
        for ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_":
            if ch not in self.occ:
                self.assertEqual(self.occ.get(ch, 0), 0)

    def test_distinct_distribution_and_examples(self):
        self.assertEqual(dict(sorted(self.dist.items())), {'E': 1, 'G': 1, 'R': 1, 'S': 2, 'T': 1, '_': 3, 'b': 1, 'c': 3, 'd': 5, 'e': 9, 'g': 1, 'h': 3, 'k': 2, 'm': 1, 'n': 9, 'o': 2, 'p': 3, 'r': 9, 's': 19, 't': 19, 'v': 4, 'w': 1, 'x': 1, 'y': 1})
        self.assertEqual(sum(self.dist.values()), 102)
        examples = {f: sorted({i for i in self.ids if i[-1] == f})[:3]
                    for f, _ in sorted(self.occ.items(), key=lambda x: (-x[1], x[0]))[:5]}
        self.assertEqual(examples, {'s': ['args', 'colors', 'cubes'], 't': ['add_argument', 'analytic_point', 'belt'], 'r': ['ArgumentParser', 'DictWriter', 'ValueError'], 'h': ['abspath', 'fh', 'path'], 'p': ['ap', 'dump', 'gap']})

    def test_no_identifier_final_doc_anchors(self):
        lowered = self.doc.lower()
        self.assertEqual(lowered.count("identifier-final"), 0)
        self.assertEqual(lowered.count("identifier final"), 0)
        self.assertEqual(lowered.count("final-letter"), 0)

    def test_documented_anchors(self):
        self.assertEqual(self.doc.count('MEASURED-VERIFIED 12/12'), 1)
        self.assertEqual(self.doc.count('cycle 10.36 s/cube'), 2)
        self.assertEqual(self.doc.count('saturation 0.79%'), 2)
        self.assertEqual(self.doc.count('13.0 cubes/min claim are withdrawn'), 1)


if __name__ == "__main__":
    unittest.main()
