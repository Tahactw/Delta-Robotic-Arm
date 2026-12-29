"""Static identifier-vowel contract for sweep.py (issue #3951).

Stdlib-only AST/text test: the target is parsed, never imported or
executed. Identifiers are every occurrence of ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name and ast.Attribute.attr
(Python 3.12 AST); vowels = aeiouAEIOU, counted case-insensitively.
No identifier-vowel anchors exist in THROUGHPUT.md (code-only divergence,
pinned below); documented anchors are pinned separately so the
analytic/measured layers stay distinct. Measured 12/12, cycle 10.36, saturation 0.79% are Dash gate record, not re-measured; withdrawn 13.0 kept.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sweep.py"
DOC = ROOT / "THROUGHPUT.md"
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
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(self.distinct), 102)
        self.assertEqual(sum(1 for i in self.ids if vowel_count(i) == 0), 50)
        self.assertEqual(sum(1 for i in self.distinct if vowel_count(i) == 0), 8)
        self.assertEqual(sum(vowel_count(i) for i in self.ids), 669)

    def test_vowel_char_distribution(self):
        self.assertEqual(
            {v: sum(i.lower().count(v) for i in self.ids) for v in VOWELS},
            {'a': 177, 'e': 178, 'i': 83, 'o': 166, 'u': 65},
        )
        self.assertEqual(
            {v: sum(i.lower().count(v) for i in self.distinct) for v in VOWELS},
            {'a': 45, 'e': 64, 'i': 36, 'o': 44, 'u': 20},
        )

    def test_vowels_per_identifier_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(vowel_count(i) for i in self.ids).items())),
            {0: 50, 1: 180, 2: 110, 3: 44, 4: 22, 5: 7, 7: 2},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(vowel_count(i) for i in self.distinct).items())),
            {0: 8, 1: 32, 2: 31, 3: 17, 4: 8, 5: 5, 7: 1},
        )
        # Absent counts above the maximum are pinned zero.
        for k in range(7 + 1, 7 + 4):
            self.assertEqual(
                sum(1 for i in self.ids if vowel_count(i) == k), 0)

    def test_examples(self):
        self.assertEqual(
            sorted({i for i in self.ids if vowel_count(i) == 7}),
            ['MAX_CLAIMED_PER_COLOR'],
        )
        self.assertEqual(
            sorted({i for i in self.ids if vowel_count(i) == 0}),
            ['b', 'csv', 'fh', 'm', 'r', 'sc', 'str', 'sys'],
        )

    def test_no_identifier_vowel_doc_anchors_and_documented_anchors(self):
        lowered = self.doc.lower()
        self.assertEqual(lowered.count("identifier-vowel"), 0)
        self.assertEqual(lowered.count("identifier vowel"), 0)
        self.assertEqual(lowered.count("vowel"), 0)
        self.assertEqual(self.doc.count('MEASURED-VERIFIED 12/12'), 1)
        self.assertEqual(self.doc.count('cycle 10.36 s/cube'), 2)
        self.assertEqual(self.doc.count('saturation 0.79%'), 2)
        self.assertEqual(self.doc.count('13.0 cubes/min claim are withdrawn'), 1)


if __name__ == "__main__":
    unittest.main()
