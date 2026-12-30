"""Identifier-anagram parity for log_triage.py (Issue #4401, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "log_triage.py"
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


class TestLogTriageIdentAnagram(unittest.TestCase):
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
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.ana_occ), 80)
        self.assertEqual(len(self.anagram_set), 10)
        self.assertEqual(len(self.ids) - len(self.ana_occ), 983)
        self.assertEqual(len(self.groups), 5)

    def test_distinct_list_and_largest_group(self):
        self.assertEqual(sorted(self.anagram_set), ['Path', 'SeedTriage', 'Thresholds', '__file__', '__name__', 'file', 'name', 'path', 'thresholds', 'triage_seed'])
        largest = max((len(v) for v in self.groups.values()), default=0)
        self.assertEqual(largest, 2)
        self.assertEqual(
            {k: v for k, v in self.groups.items() if len(v) == largest},
            {'adeeegirst': ['SeedTriage', 'triage_seed'], 'aemn': ['__name__', 'name'], 'ahpt': ['Path', 'path'], 'dehhlorsst': ['Thresholds', 'thresholds'], 'efil': ['__file__', 'file']},
        )

    def test_group_size_distribution(self):
        pp = collections.Counter(self.gsize[x] for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 983, 2: 80})
        self.assertEqual(
            dict(sorted(collections.Counter(
                self.gsize[x] for x in self.distinct).items())),
            {0: 197, 2: 10},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [1],
        )

    def test_full_anagram_group_mapping(self):
        self.assertEqual(self.groups, {'adeeegirst': ['SeedTriage', 'triage_seed'], 'aemn': ['__name__', 'name'], 'ahpt': ['Path', 'path'], 'dehhlorsst': ['Thresholds', 'thresholds'], 'efil': ['__file__', 'file']})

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
