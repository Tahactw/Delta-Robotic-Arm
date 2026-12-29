"""Static identifier-vowel contract for pid_compare.py (issue #3949).

Stdlib-only AST/text test: the target is parsed, never imported or
executed. Identifiers are every occurrence of ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name and ast.Attribute.attr
(Python 3.12 AST); vowels = aeiouAEIOU, counted case-insensitively.
No identifier-vowel anchors exist in PID.md (code-only divergence,
pinned below); documented anchors are pinned separately so the
analytic/measured layers stay distinct. kp=8/kd=0.55/ki=1.2, cap 1.40, clamp 0.03; bench analytic, PD seed 42 not claimed.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pid_compare.py"
DOC = ROOT / "PID.md"
VOWELS = "aeiou"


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


def vowel_count(name):
    return sum(c.lower() in VOWELS for c in name)


class IdentVowelsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = identifiers()
        cls.distinct = set(cls.ids)
        cls.doc = DOC.read_text(encoding="utf-8")

    def test_totals(self):
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(self.distinct), 134)
        self.assertEqual(sum(1 for i in self.ids if vowel_count(i) == 0), 136)
        self.assertEqual(sum(1 for i in self.distinct if vowel_count(i) == 0), 24)
        self.assertEqual(sum(vowel_count(i) for i in self.ids), 576)

    def test_vowel_char_distribution(self):
        self.assertEqual(
            {v: sum(i.lower().count(v) for i in self.ids) for v in VOWELS},
            {'a': 193, 'e': 146, 'i': 85, 'o': 100, 'u': 52},
        )
        self.assertEqual(
            {v: sum(i.lower().count(v) for i in self.distinct) for v in VOWELS},
            {'a': 75, 'e': 70, 'i': 44, 'o': 34, 'u': 23},
        )

    def test_vowels_per_identifier_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(vowel_count(i) for i in self.ids).items())),
            {0: 136, 1: 168, 2: 76, 3: 41, 4: 21, 5: 2, 6: 4, 7: 1, 8: 1},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(vowel_count(i) for i in self.distinct).items())),
            {0: 24, 1: 44, 2: 29, 3: 19, 4: 11, 5: 2, 6: 3, 7: 1, 8: 1},
        )
        # Absent counts above the maximum are pinned zero.
        for k in range(8 + 1, 8 + 4):
            self.assertEqual(
                sum(1 for i in self.ids if vowel_count(i) == k), 0)

    def test_examples(self):
        self.assertEqual(
            sorted({i for i in self.ids if vowel_count(i) == 8}),
            ['saturation_fraction'],
        )
        self.assertEqual(
            sorted({i for i in self.ids if vowel_count(i) == 0}),
            ['DT', 'KD', 'KP', '_', 'c', 'csv', 'ctl', 'f', 'ff', 'k', 'm', 'p', 'plt', 'q', 'qd', 'qdd', 'qq', 'r', 'sqrt', 'ss', 'sys', 't', 'w', 'x'],
        )

    def test_no_identifier_vowel_doc_anchors_and_documented_anchors(self):
        lowered = self.doc.lower()
        self.assertEqual(lowered.count("identifier-vowel"), 0)
        self.assertEqual(lowered.count("identifier vowel"), 0)
        self.assertEqual(lowered.count("vowel"), 0)
        self.assertEqual(self.doc.count('kp=8, kd=0.55, ki=1.2'), 1)
        self.assertEqual(self.doc.count('integral clamp ±0.03'), 2)
        self.assertEqual(self.doc.count('hard cap 1.40 N·m'), 1)
        self.assertEqual(self.doc.count('PD seed 42 | interrupted by VM restart, not claimed'), 1)


if __name__ == "__main__":
    unittest.main()
