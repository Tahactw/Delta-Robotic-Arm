"""Static identifier-final contract for seed_gate.py (issue #3920).

Stdlib-only AST/text test: the target is parsed, never imported or
executed. Identifiers are every occurrence of ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name and ast.Attribute.attr
(Python 3.12 AST); final = last character of the identifier.
No identifier-final anchors exist in RUNBOOK.md (code-only divergence,
pinned below); documented anchors are pinned separately so the
analytic/measured layers stay distinct. Torque cap 1.40 N\u00b7m.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "seed_gate.py"
DOC = ROOT / "RUNBOOK.md"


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
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(set(self.ids)), 170)
        self.assertEqual(len(self.occ), 27)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.isupper()), 20)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.islower()), 844)
        self.assertEqual(self.occ["_"], 11)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.isdigit()), 0)

    def test_occurrence_distribution(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'E': 3, 'M': 6, 'P': 3, 'S': 2, 'T': 6, '_': 11, 'a': 8, 'c': 9, 'd': 59, 'e': 89, 'f': 2, 'g': 4, 'h': 41, 'i': 2, 'k': 17, 'l': 21, 'm': 21, 'n': 35, 'p': 14, 'r': 124, 's': 197, 't': 154, 'u': 4, 'v': 5, 'w': 10, 'x': 4, 'y': 24})
        top5 = sorted(self.occ.items(), key=lambda x: (-x[1], x[0]))[:5]
        self.assertEqual(top5, [('s', 197), ('t', 154), ('r', 124), ('e', 89), ('d', 59)])
        for ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_":
            if ch not in self.occ:
                self.assertEqual(self.occ.get(ch, 0), 0)

    def test_distinct_distribution_and_examples(self):
        self.assertEqual(dict(sorted(self.dist.items())), {'E': 2, 'M': 2, 'P': 1, 'S': 1, 'T': 2, '_': 4, 'a': 1, 'c': 2, 'd': 8, 'e': 22, 'f': 1, 'g': 2, 'h': 4, 'i': 1, 'k': 1, 'l': 6, 'm': 6, 'n': 9, 'p': 4, 'r': 20, 's': 28, 't': 31, 'u': 1, 'v': 2, 'w': 2, 'x': 2, 'y': 5})
        self.assertEqual(sum(self.dist.values()), 170)
        examples = {f: sorted({i for i in self.ids if i[-1] == f})[:3]
                    for f, _ in sorted(self.occ.items(), key=lambda x: (-x[1], x[0]))[:5]}
        self.assertEqual(examples, {'s': ['Thresholds', 'abs', 'args'], 't': ['SeedResult', 'SystemExit', '_require_int'], 'r': ['ArgumentParser', 'DataError', 'DictReader'], 'e': ['Iterable', 'Sequence', '_parse_finite'], 'd': ['append', 'evaluate_seed', 'failed']})

    def test_no_identifier_final_doc_anchors(self):
        lowered = self.doc.lower()
        self.assertEqual(lowered.count("identifier-final"), 0)
        self.assertEqual(lowered.count("identifier final"), 0)
        self.assertEqual(lowered.count("final-letter"), 0)

    def test_documented_anchors(self):
        self.assertEqual(self.doc.count('6/6 verified'), 2)
        self.assertEqual(self.doc.count('1.40 N·m'), 2)
        self.assertEqual(self.doc.count("seed_gate"), 0)


if __name__ == "__main__":
    unittest.main()
