"""Identifier-consonant-cluster parity for kinematics.py (Issue #4370, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Consonants are exactly ASCII letters except aeiouAEIOU (y/Y counts as a
consonant; digits and _ break runs). A consonant cluster is a maximal
contiguous run of consonants with length >= 2; a consonant-cluster
identifier contains at least one such cluster (cluster strings as-is case).
Code-only divergence pinned: no identifier-consonant-cluster anchors in repo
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
    return re.findall(r"[bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ]+", s)


def _clusters(s):
    return [r for r in _runs(s) if len(r) >= 2]


def _maxrun(s):
    return max((len(r) for r in _runs(s)), default=0)


class TestKinematicsIdentConsonantCluster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.vc = [s for s in cls.ids if _clusters(s)]
        cls.vcd = sorted(set(cls.vc))

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)
        self.assertEqual(len(self.vc), 101)
        self.assertEqual(len(self.vcd), 28)
        self.assertEqual(len(self.ids) - len(self.vc), 100)
        self.assertEqual(
            sum(len(_clusters(x)) for x in self.ids), 108)

    def test_distinct_list_and_longest_run(self):
        self.assertEqual(self.vcd, ['PHIS', 'Rb', 'Rp', 'ValueError', 'ZB', 'abs', 'all', 'append', 'arctan2', 'array', 'asarray', 'cands', 'dt', 'dz', 'elbows', 'float', 'isfinite', 'linalg', 'negb', 'norm', 'np', 'perp', 'phi', 'print', 'qs', 'round', 'shape', 'sqrt'])
        self.assertEqual(
            max((_maxrun(x) for x in self.ids), default=0), 4)
        self.assertEqual(
            [x for x in self.vcd if _maxrun(x) == 4],
            ['sqrt'],
        )

    def test_max_consonant_run_distribution(self):
        pp = collections.Counter(_maxrun(x) for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 21, 1: 79, 2: 96, 3: 3, 4: 2})
        self.assertEqual(
            dict(sorted(collections.Counter(
                _maxrun(x) for x in self.distinct).items())),
            {0: 5, 1: 25, 2: 25, 3: 2, 4: 1},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [],
        )

    def test_cluster_string_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.ids for c in _clusters(x)).items())),
            {'PH': 3, 'Rb': 2, 'Rp': 3, 'ZB': 2, 'bs': 1, 'dt': 3, 'dz': 5, 'fl': 1, 'gb': 2, 'lb': 3, 'lg': 1, 'll': 2, 'nd': 4, 'nds': 2, 'np': 26, 'nt': 2, 'ph': 8, 'pp': 2, 'pr': 2, 'qs': 6, 'rct': 1, 'rm': 1, 'rp': 3, 'rr': 15, 'sf': 2, 'sh': 1, 'sqrt': 2, 'ws': 3},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.distinct for c in _clusters(x)).items())),
            {'PH': 1, 'Rb': 1, 'Rp': 1, 'ZB': 1, 'bs': 1, 'dt': 1, 'dz': 1, 'fl': 1, 'gb': 1, 'lb': 1, 'lg': 1, 'll': 1, 'nd': 2, 'nds': 1, 'np': 1, 'nt': 1, 'ph': 1, 'pp': 1, 'pr': 1, 'qs': 1, 'rct': 1, 'rm': 1, 'rp': 1, 'rr': 3, 'sf': 1, 'sh': 1, 'sqrt': 1, 'ws': 1},
        )

    def test_no_documented_identifier_consonant_cluster_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-consonant-cluster" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
