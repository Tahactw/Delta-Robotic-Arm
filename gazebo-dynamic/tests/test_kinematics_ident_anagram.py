"""Identifier-anagram parity for kinematics.py (Issue #4400, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Anagram signature = sorted ASCII letters of the identifier, lowercased
(digits and _ excluded). An anagram group is a signature shared by at
least two distinct identifiers (as-is case distinct); an anagram
identifier is a distinct identifier in such a group.
Code-only divergence pinned: no identifier-anagram anchors in repo
Markdown.
"""
import ast
import collections
import pathlib
import string
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"
LETTERS = set(string.ascii_letters)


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


def _sig(s):
    return "".join(sorted(c.lower() for c in s if c in LETTERS))


class TestKinematicsIdentAnagram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        groups = {}
        for s in cls.distinct:
            groups.setdefault(_sig(s), []).append(s)
        cls.groups = {
            k: sorted(v) for k, v in sorted(groups.items()) if len(v) >= 2
        }
        cls.anagram_set = set(s for v in cls.groups.values() for s in v)
        cls.ana_occ = [s for s in cls.ids if s in cls.anagram_set]
        cls.gsize = {
            s: len(cls.groups[_sig(s)]) if s in cls.anagram_set else 0
            for s in cls.distinct
        }

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)
        self.assertEqual(len(self.ana_occ), 23)
        self.assertEqual(len(self.anagram_set), 8)
        self.assertEqual(len(self.ids) - len(self.ana_occ), 178)
        self.assertEqual(len(self.groups), 4)

    def test_distinct_list_and_largest_group(self):
        self.assertEqual(sorted(self.anagram_set), ['A', 'L1', 'L2', 'a', 'deg2rad', 'h', 'h2', 'rad2deg'])
        largest = max((len(v) for v in self.groups.values()), default=0)
        self.assertEqual(largest, 2)
        self.assertEqual(
            {k: v for k, v in self.groups.items() if len(v) == largest},
            {'a': ['A', 'a'], 'addegr': ['deg2rad', 'rad2deg'], 'h': ['h', 'h2'], 'l': ['L1', 'L2']},
        )

    def test_group_size_distribution(self):
        pp = collections.Counter(self.gsize[x] for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 178, 2: 23})
        self.assertEqual(
            dict(sorted(collections.Counter(
                self.gsize[x] for x in self.distinct).items())),
            {0: 50, 2: 8},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [1],
        )

    def test_full_anagram_group_mapping(self):
        self.assertEqual(self.groups, {'a': ['A', 'a'], 'addegr': ['deg2rad', 'rad2deg'], 'h': ['h', 'h2'], 'l': ['L1', 'L2']})

    def test_no_documented_identifier_anagram_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-anagram" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
