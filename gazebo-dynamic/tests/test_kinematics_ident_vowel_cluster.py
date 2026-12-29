"""Identifier-vowel-cluster parity for kinematics.py (Issue #4340, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Vowels are exactly aeiouAEIOU (y is not a vowel). A vowel cluster is a
maximal contiguous run of vowels with length >= 2; a vowel-cluster
identifier contains at least one such cluster (cluster strings as-is case).
Code-only divergence pinned: no identifier-vowel-cluster anchors in repo
Markdown.
"""
import ast
import collections
import pathlib
import re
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


def _runs(s):
    return re.findall(r"[aeiouAEIOU]+", s)


def _clusters(s):
    return [r for r in _runs(s) if len(r) >= 2]


def _maxrun(s):
    return max((len(r) for r in _runs(s)), default=0)


class TestKinematicsIdentVowelCluster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.vc = [s for s in cls.ids if _clusters(s)]
        cls.vcd = sorted(set(cls.vc))

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)
        self.assertEqual(len(self.vc), 8)
        self.assertEqual(len(self.vcd), 3)
        self.assertEqual(len(self.ids) - len(self.vc), 193)
        self.assertEqual(
            sum(len(_clusters(x)) for x in self.ids), 8)

    def test_distinct_list_and_longest_run(self):
        self.assertEqual(self.vcd, ['ValueError', 'float', 'round'])
        self.assertEqual(
            max((_maxrun(x) for x in self.ids), default=0), 3)
        self.assertEqual(
            [x for x in self.vcd if _maxrun(x) == 3],
            ['ValueError'],
        )

    def test_max_vowel_run_distribution(self):
        pp = collections.Counter(_maxrun(x) for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 102, 1: 91, 2: 3, 3: 5})
        self.assertEqual(
            dict(sorted(collections.Counter(
                _maxrun(x) for x in self.distinct).items())),
            {0: 21, 1: 34, 2: 2, 3: 1},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [],
        )

    def test_cluster_string_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.ids for c in _clusters(x)).items())),
            {'oa': 1, 'ou': 2, 'ueE': 5},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.distinct for c in _clusters(x)).items())),
            {'oa': 1, 'ou': 1, 'ueE': 1},
        )

    def test_no_documented_identifier_vowel_cluster_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-vowel-cluster" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
