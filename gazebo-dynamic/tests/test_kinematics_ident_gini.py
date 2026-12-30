"""Identifier-gini parity for kinematics.py (Issue #4490, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifiers collected from Name.id, arg.arg, FunctionDef/AsyncFunctionDef/
ClassDef.name, Attribute.attr, keyword.arg (skip None), distinct
case-sensitively. With n distinct, N total, and frequencies x sorted
ascending, Gini G = (2 * sum(i * x_i for i in 1..n)) / (n * N)
- (n + 1) / n; G = 0.0 when n <= 1 or N == 0. Top shares use frequency
descending, identifier ascending tie-break.
Code-only divergence pinned: no identifier-gini anchors in repo Markdown.
"""
import ast
import collections
import pathlib
import statistics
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


class TestKinematicsIdentGini(unittest.TestCase):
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

    def test_mean_median_and_gini(self):
        total = len(self.ids)
        n = len(self.distinct)
        xs = sorted(self.freq.values())
        gini = (
            (2 * sum((i + 1) * v for i, v in enumerate(xs))) / (n * total)
            - (n + 1) / n
            if n > 1 and total
            else 0.0
        )
        self.assertEqual(round(total / n, 12), 3.465517241379)
        self.assertEqual(statistics.median(xs), 3.0)
        self.assertEqual(round(gini, 12), 0.412677989364)

    def test_top_shares_top10_and_frequency_of_frequencies(self):
        total = len(self.ids)
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))

        def share(k):
            return round(sum(v for _, v in ranked[:k]) / total, 12)

        self.assertEqual(share(1), 0.129353233831)
        self.assertEqual(share(5), 0.323383084577)
        self.assertEqual(share(10), 0.452736318408)
        self.assertEqual(ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(
            dict(sorted(collections.Counter(self.freq.values()).items())),
            {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1},
        )

    def test_no_documented_identifier_gini_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-gini" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
