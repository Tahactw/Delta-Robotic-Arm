"""Static identifier-vowel contract for seed_gate.py (issue #3950).

Stdlib-only AST/text test: the target is parsed, never imported or
executed. Identifiers are every occurrence of ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name and ast.Attribute.attr
(Python 3.12 AST); vowels = aeiouAEIOU, counted case-insensitively.
No identifier-vowel anchors exist in RUNBOOK.md (code-only divergence,
pinned below); documented anchors are pinned separately so the
analytic/measured layers stay distinct. Torque cap 1.40 N·m, seeds 7+42 6/6 verified.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "seed_gate.py"
DOC = ROOT / "RUNBOOK.md"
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
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(sum(1 for i in self.ids if vowel_count(i) == 0), 89)
        self.assertEqual(sum(1 for i in self.distinct if vowel_count(i) == 0), 11)
        self.assertEqual(sum(vowel_count(i) for i in self.ids), 2045)

    def test_vowel_char_distribution(self):
        self.assertEqual(
            {v: sum(i.lower().count(v) for i in self.ids) for v in VOWELS},
            {'a': 493, 'e': 675, 'i': 276, 'o': 301, 'u': 300},
        )
        self.assertEqual(
            {v: sum(i.lower().count(v) for i in self.distinct) for v in VOWELS},
            {'a': 99, 'e': 169, 'i': 70, 'o': 69, 'u': 61},
        )

    def test_vowels_per_identifier_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(vowel_count(i) for i in self.ids).items())),
            {0: 89, 1: 202, 2: 265, 3: 106, 4: 133, 5: 52, 6: 12, 7: 5, 8: 3, 9: 8},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(vowel_count(i) for i in self.distinct).items())),
            {0: 11, 1: 37, 2: 39, 3: 29, 4: 27, 5: 17, 6: 4, 7: 2, 8: 1, 9: 3},
        )
        # Absent counts above the maximum are pinned zero.
        for k in range(9 + 1, 9 + 4):
            self.assertEqual(
                sum(1 for i in self.ids if vowel_count(i) == k), 0)

    def test_examples(self):
        self.assertEqual(
            sorted({i for i in self.ids if vowel_count(i) == 9}),
            ['DEFAULT_MAX_CLOSURE_MEAN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'UnicodeDecodeError'],
        )
        self.assertEqual(
            sorted({i for i in self.ids if vowel_count(i) == 0}),
            ['_', 'c', 'cl', 'csv', 'm', 'msgs', 'r', 's', 'str', 'sys', 'tmp'],
        )

    def test_no_identifier_vowel_doc_anchors_and_documented_anchors(self):
        lowered = self.doc.lower()
        self.assertEqual(lowered.count("identifier-vowel"), 0)
        self.assertEqual(lowered.count("identifier vowel"), 0)
        self.assertEqual(lowered.count("vowel"), 0)
        self.assertEqual(self.doc.count('6/6 verified'), 2)
        self.assertEqual(self.doc.count('1.40 N·m'), 2)
        self.assertEqual(self.doc.count('seed_gate'), 0)


if __name__ == "__main__":
    unittest.main()
