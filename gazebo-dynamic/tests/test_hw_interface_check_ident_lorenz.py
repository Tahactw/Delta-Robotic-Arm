"""Identifier-lorenz parity for hw_interface_check.py (Issue #4582, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Frequencies sorted ascending; Lorenz L(k/n)=sum smallest k / N;
decile k_d=floor(d*n/10); edge cases per Issue.
Code-only divergence pinned: no identifier-lorenz anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import statistics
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


def _lorenz(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0 or n == 0:
        return [0.0] * 9, 0.0, 0.0, 0.0, 0.0, [(0.0, 0.0)]
    xs = sorted(freq.values())
    cum = [0]
    for x in xs:
        cum.append(cum[-1] + x)

    def share_k(k):
        return round(cum[k] / total, 12)

    deciles = [share_k(math.floor(d * n / 10)) for d in range(1, 10)]
    points = [(round(k / n, 12), share_k(k)) for k in
              [0, math.floor(n / 4), math.floor(n / 2), math.floor(3 * n / 4), n]]
    return (deciles, share_k(math.floor(n / 2)), share_k(math.floor(n / 4)),
            round(1 - deciles[8], 12),
            round(1 - share_k(math.floor(3 * n / 4)), 12), points)


class TestHwInterfaceCheckIdentLorenz(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        (cls.deciles, cls.bottom_half, cls.bottom_quartile, cls.top_decile,
         cls.top_quartile, cls.points) = _lorenz(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 16)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['get'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])

    def test_mean_median_and_decile_shares(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 3.389830508475)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 2)
        self.assertEqual(self.deciles, [0.025, 0.055, 0.09, 0.15, 0.21, 0.295, 0.395, 0.515, 0.685])

    def test_half_quartile_top_shares_points_top10_and_fof(self):
        self.assertEqual(self.bottom_half, 0.21)
        self.assertEqual(self.bottom_quartile, 0.07)
        self.assertEqual(self.top_decile, 0.315)
        self.assertEqual(self.top_quartile, 0.545)
        self.assertEqual(self.points, [(0.0, 0.0), (0.237288135593, 0.07), (0.491525423729, 0.21), (0.745762711864, 0.455), (1.0, 1.0)])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_lorenz_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-lorenz" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
