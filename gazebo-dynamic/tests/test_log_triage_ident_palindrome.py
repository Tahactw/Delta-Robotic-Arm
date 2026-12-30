"""Identifier-palindrome parity for log_triage.py (Issue #4281, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "log_triage.py"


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


class TestLogTriageIdentPalindrome(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.pal = [s for s in cls.ids if s == s[::-1]]
        cls.pald = sorted(set(cls.pal))

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.pal), 80)
        self.assertEqual(len(self.pald), 9)
        self.assertEqual(len(self.ids) - len(self.pal), 983)

    def test_distinct_palindrome_list_and_longest(self):
        self.assertEqual(self.pald, ['a', 'b', 'c', 'd', 'i', 'r', 'sys', 't', 'v'])
        self.assertEqual(
            max((len(x) for x in self.pald), default=0), 3
        )
        self.assertEqual(
            [x for x in self.pald if len(x) == 3],
            ['sys'],
        )

    def test_full_palindrome_occurrence_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.pal).items())), {'a': 2, 'b': 2, 'c': 13, 'd': 7, 'i': 13, 'r': 35, 'sys': 2, 't': 2, 'v': 4}
        )

    def test_palindrome_by_length_absent_and_single_char(self):
        bylen = collections.Counter(len(x) for x in self.pal)
        self.assertEqual(dict(sorted(bylen.items())), {1: 78, 3: 2})
        self.assertEqual(
            dict(sorted(collections.Counter(
                len(x) for x in self.pald).items())),
            {1: 8, 3: 1},
        )
        self.assertEqual(
            [i for i in range(1, 3 + 1) if i not in bylen],
            [2],
        )
        self.assertEqual(sum(len(x) == 1 for x in self.pal), 78)
        self.assertEqual(
            sum(len(x) == 1 for x in self.pald), 8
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
