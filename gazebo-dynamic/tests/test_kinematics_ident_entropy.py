"""Identifier-entropy parity for kinematics.py (Issue #4460, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifiers collected from Name.id, arg.arg, FunctionDef/AsyncFunctionDef/
ClassDef.name, Attribute.attr, keyword.arg (skip None), distinct
case-sensitively. For distinct identifier frequency f and total N,
p = f/N; Shannon entropy H = -sum(p * log2(p)) bits; effective
vocabulary = 2**H; normalized entropy = H / log2(distinct).
Code-only divergence pinned: no identifier-entropy anchors in repo Markdown.
"""
import ast
import collections
import math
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


class TestKinematicsIdentEntropy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 26)
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == maxf),
            ['np'],
        )
        self.assertEqual(minf, 1)
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == minf),
            ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'],
        )

    def test_entropy_values(self):
        total = len(self.ids)
        entropy = -sum(
            (f / total) * math.log2(f / total) for f in self.freq.values()
        )
        effective = 2 ** entropy
        normalized = (
            entropy / math.log2(len(self.distinct))
            if len(self.distinct) > 1
            else 0.0
        )
        self.assertEqual(round(entropy, 12), 5.353156711168)
        self.assertEqual(round(effective, 12), 40.875280085633)
        self.assertEqual(round(normalized, 12), 0.913822819777)

    def test_top10_and_frequency_of_frequencies(self):
        self.assertEqual(
            sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)],
        )
        self.assertEqual(
            dict(sorted(collections.Counter(self.freq.values()).items())),
            {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1},
        )

    def test_no_documented_identifier_entropy_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-entropy" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
