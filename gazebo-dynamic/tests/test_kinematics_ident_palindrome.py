"""Identifier-palindrome parity for kinematics.py (Issue #4280, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Palindrome = identifier exactly equals its reverse, case-sensitive, as-is;
single-character identifiers count as palindromes.
Code-only divergence pinned: no identifier-palindrome anchors in repo
Markdown.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"


def _identifiers():
    tree = ast.parse(TARGET.read_text(encoding="utf-8"))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
    return out


class TestKinematicsIdentPalindrome(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.pal = [s for s in cls.ids if s == s[::-1]]
        cls.pald = sorted(set(cls.pal))

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)
        self.assertEqual(len(self.pal), 57)
        self.assertEqual(len(self.pald), 14)
        self.assertEqual(len(self.ids) - len(self.pal), 144)

    def test_distinct_palindrome_list_and_longest(self):
        self.assertEqual(self.pald, ['A', 'S', 'a', 'b', 'c', 'd', 'e', 'h', 'i', 'p', 'q', 't', 'u', 'v'])
        self.assertEqual(
            max((len(x) for x in self.pald), default=0), 1
        )
        self.assertEqual(
            [x for x in self.pald if len(x) == 1],
            ['A', 'S', 'a', 'b', 'c', 'd', 'e', 'h', 'i', 'p', 'q', 't', 'u', 'v'],
        )

    def test_full_palindrome_occurrence_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.pal).items())), {'A': 4, 'S': 3, 'a': 3, 'b': 3, 'c': 3, 'd': 4, 'e': 4, 'h': 2, 'i': 3, 'p': 15, 'q': 2, 't': 2, 'u': 7, 'v': 2}
        )

    def test_palindrome_by_length_absent_and_single_char(self):
        bylen = collections.Counter(len(x) for x in self.pal)
        self.assertEqual(dict(sorted(bylen.items())), {1: 57})
        self.assertEqual(
            dict(sorted(collections.Counter(
                len(x) for x in self.pald).items())),
            {1: 14},
        )
        self.assertEqual(
            [i for i in range(1, 1 + 1) if i not in bylen],
            [],
        )
        self.assertEqual(sum(len(x) == 1 for x in self.pal), 57)
        self.assertEqual(
            sum(len(x) == 1 for x in self.pald), 14
        )

    def test_no_documented_identifier_palindrome_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-palindrome" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
