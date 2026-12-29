"""Identifier-trigram parity for kinematics.py (Issue #4160, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Code-only divergence pinned: no identifier-trigram anchors in repo Markdown.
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
    return out


def _trigrams(identifier):
    return [identifier[i:i + 3] for i in range(len(identifier) - 2)]


class TestKinematicsIdentTrigram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [t for s in cls.ids for t in _trigrams(s)]
        cls.dist = [t for s in cls.distinct for t in _trigrams(s)]

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 57)
        self.assertEqual(len(self.occ), 210)
        self.assertEqual(len(self.dist), 96)
        self.assertEqual(len(set(self.occ)), 91)
        self.assertEqual(len(set(self.dist)), 91)

    def test_per_identifier_distributions(self):
        self.assertEqual(
            dict(sorted(collections.Counter(len(_trigrams(s)) for s in self.ids).items())),
            {0: 128, 1: 22, 2: 14, 3: 17, 4: 6, 5: 4, 6: 3, 7: 1, 8: 5},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(len(_trigrams(s)) for s in self.distinct).items())),
            {0: 27, 1: 7, 2: 6, 3: 6, 4: 3, 5: 4, 6: 2, 7: 1, 8: 1},
        )

    def test_max_and_top_trigrams(self):
        occ = collections.Counter(self.occ)
        dist = collections.Counter(self.dist)
        self.assertEqual(max(occ.values()), 10)
        self.assertEqual(max(dist.values()), 2)
        self.assertEqual(sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('arr', 10), ('ray', 10), ('rra', 10), ('phi', 8), ('Err', 5), ('Val', 5), ('alu', 5), ('eEr', 5), ('lue', 5), ('ror', 5)])
        self.assertEqual(sorted(dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('arr', 2), ('deg', 2), ('rad', 2), ('ray', 2), ('rra', 2), ('2de', 1), ('2ra', 1), ('Err', 1), ('HIS', 1), ('L2e', 1)])

    def test_no_trigram_absent_and_longest(self):
        self.assertEqual(sum(len(s) < 3 for s in self.ids), 128)
        self.assertEqual(sum(len(s) < 3 for s in self.distinct), 27)
        self.assertEqual(sorted({s for s in self.ids if len(s) < 3}), ['A', 'L1', 'L2', 'Rb', 'Rp', 'S', 'ZB', 'a', 'b', 'c', 'd', 'dt', 'du', 'dz', 'e', 'h', 'h2', 'i', 'ik', 'np', 'p', 'q', 'qs', 'r2', 't', 'u', 'v'])
        per = collections.Counter(len(_trigrams(s)) for s in self.ids)
        self.assertEqual([i for i in range(max(per) + 1) if i not in per], [])
        self.assertEqual(sorted(self.distinct, key=lambda s: (-len(s), s))[:5], ['ValueError', 'enumerate', '__name__', 'isfinite', 'arctan2'])

    def test_no_documented_identifier_trigram_anchors(self):
        hits = []
        for path in ROOT.rglob("*.md"):
            if ".git" in path.parts:
                continue
            if "identifier-trigram" in path.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
