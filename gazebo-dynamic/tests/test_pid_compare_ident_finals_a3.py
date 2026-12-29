"""Static identifier-final contract for pid_compare.py (issue #3919).

Stdlib-only AST/text test: the target is parsed, never imported or
executed. Identifiers are every occurrence of ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name and ast.Attribute.attr
(Python 3.12 AST); final = last character of the identifier.
No identifier-final anchors exist in PID.md (code-only divergence,
pinned below); documented anchors are pinned separately so the
analytic/measured layers stay distinct. Torque cap 1.40 N\u00b7m.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pid_compare.py"
DOC = ROOT / "PID.md"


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
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(set(self.ids)), 134)
        self.assertEqual(len(self.occ), 31)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.isupper()), 36)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.islower()), 397)
        self.assertEqual(self.occ["_"], 17)
        self.assertEqual(sum(v for c, v in self.occ.items() if c.isdigit()), 0)

    def test_occurrence_distribution(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'D': 9, 'G': 2, 'M': 2, 'N': 2, 'P': 11, 'T': 10, '_': 17, 'a': 5, 'b': 1, 'c': 2, 'd': 19, 'e': 23, 'f': 10, 'g': 15, 'h': 20, 'i': 9, 'k': 8, 'l': 23, 'm': 13, 'n': 20, 'o': 3, 'p': 26, 'q': 10, 'r': 31, 's': 75, 't': 34, 'u': 8, 'v': 4, 'w': 5, 'x': 29, 'y': 4})
        top5 = sorted(self.occ.items(), key=lambda x: (-x[1], x[0]))[:5]
        self.assertEqual(top5, [('s', 75), ('t', 34), ('r', 31), ('x', 29), ('p', 26)])
        for ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_":
            if ch not in self.occ:
                self.assertEqual(self.occ.get(ch, 0), 0)

    def test_distinct_distribution_and_examples(self):
        self.assertEqual(dict(sorted(self.dist.items())), {'D': 3, 'G': 1, 'M': 1, 'N': 1, 'P': 3, 'T': 2, '_': 3, 'a': 2, 'b': 1, 'c': 1, 'd': 7, 'e': 10, 'f': 3, 'g': 6, 'h': 4, 'i': 2, 'k': 2, 'l': 7, 'm': 4, 'n': 7, 'o': 1, 'p': 7, 'q': 2, 'r': 8, 's': 23, 't': 13, 'u': 1, 'v': 2, 'w': 2, 'x': 3, 'y': 2})
        self.assertEqual(sum(self.dist.values()), 134)
        examples = {f: sorted({i for i in self.ids if i[-1] == f})[:3]
                    for f, _ in sorted(self.occ.items(), key=lambda x: (-x[1], x[0]))[:5]}
        self.assertEqual(examples, {'s': ['FeedforwardParams', 'abs', 'args'], 't': ['add_argument', 'float', 'insert'], 'r': ['ArgumentParser', 'DictReader', 'TorqueController'], 'x': ['ax', 'max', 'x'], 'p': ['ap', 'dump', 'p']})

    def test_no_identifier_final_doc_anchors(self):
        lowered = self.doc.lower()
        self.assertEqual(lowered.count("identifier-final"), 0)
        self.assertEqual(lowered.count("identifier final"), 0)
        self.assertEqual(lowered.count("final-letter"), 0)

    def test_documented_anchors(self):
        self.assertEqual(self.doc.count('kp=8, kd=0.55, ki=1.2'), 1)
        self.assertEqual(self.doc.count('integral clamp ±0.03'), 2)
        self.assertEqual(self.doc.count('hard cap 1.40 N·m'), 1)
        self.assertEqual(self.doc.count('PD seed 42 | interrupted by VM restart, not claimed'), 1)


if __name__ == "__main__":
    unittest.main()
