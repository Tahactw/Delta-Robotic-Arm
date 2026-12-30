"""Identifier-double-letter parity for hw_interface_check.py (Issue #4309, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Double-letter identifier = contains at least one pair of adjacent equal
alphabetic characters, case-sensitive, as-is (e.g. `ll` counts, `lL` does
not; adjacent equal digits/underscores do not count).
Code-only divergence pinned: no identifier-double-letter anchors in repo
Markdown.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"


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


def _pairs(s):
    return [s[i] for i in range(len(s) - 1)
            if s[i] == s[i + 1] and s[i].isalpha()]


def _run(s):
    best = cur = 1 if s else 0
    for i in range(1, len(s)):
        cur = cur + 1 if s[i] == s[i - 1] and s[i].isalpha() else 1
        best = max(best, cur)
    return best


class TestHwInterfaceCheckIdentDoubleLetter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.dl = [s for s in cls.ids if _pairs(s)]
        cls.dld = sorted(set(cls.dl))

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)
        self.assertEqual(len(self.dl), 36)
        self.assertEqual(len(self.dld), 7)
        self.assertEqual(len(self.ids) - len(self.dl), 164)
        self.assertEqual(
            sum(len(_pairs(x)) for x in self.ids), 36)

    def test_distinct_list_and_longest_run(self):
        self.assertEqual(self.dld, ['append', 'ensure_ascii', 'errors', 'freeze', 'good', 'missing', 'stderr'])
        self.assertEqual(
            max((_run(x) for x in self.ids), default=0), 2)
        self.assertEqual(
            [x for x in self.dld if _run(x) == 2],
            ['append', 'ensure_ascii', 'errors', 'freeze', 'good', 'missing', 'stderr'],
        )

    def test_pairs_per_identifier_distribution(self):
        pp = collections.Counter(len(_pairs(x)) for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 164, 1: 36})
        self.assertEqual(
            dict(sorted(collections.Counter(
                len(_pairs(x)) for x in self.distinct).items())),
            {0: 52, 1: 7},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [],
        )

    def test_doubled_letter_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(
                ch for x in self.ids for ch in _pairs(x)).items())),
            {'e': 3, 'i': 1, 'o': 4, 'p': 9, 'r': 16, 's': 3},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(
                ch for x in self.distinct for ch in _pairs(x)).items())),
            {'e': 1, 'i': 1, 'o': 1, 'p': 1, 'r': 2, 's': 1},
        )

    def test_no_documented_identifier_double_letter_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-double-letter" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
