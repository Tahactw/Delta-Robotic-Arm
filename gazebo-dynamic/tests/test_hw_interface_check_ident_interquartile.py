"""Identifier-interquartile parity for hw_interface_check.py (Issue #4699, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Quantiles: type-7 linear interpolation on ascending frequencies; Q1/median/Q3,
IQR, midhinge, trimean, quartile coefficient of dispersion, Tukey fences
(1.5*IQR), extreme fences (3*IQR), strict outlier counts/lists; edge n==0
all 0.0/empty per Issue.
Code-only divergence pinned: no identifier-interquartile anchors in repo Markdown.
"""
import ast
import collections
import math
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


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    if n == 0:
        return (0.0,) * 12 + (0, 0, 0, 0, [], [], [0.0] * 3)
    fs = sorted(freq.values())

    def quantile(q):
        h = (n - 1) * q
        lo = math.floor(h)
        hi = math.ceil(h)
        return fs[lo] + (h - lo) * (fs[hi] - fs[lo])

    q1, median, q3 = quantile(0.25), quantile(0.5), quantile(0.75)
    iqr = q3 - q1
    tukey_low, tukey_high = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    extreme_low, extreme_high = q1 - 3 * iqr, q3 + 3 * iqr
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    return (
        round(total / n, 12), round(q1, 12), round(median, 12), round(q3, 12),
        round(iqr, 12), round((q1 + q3) / 2, 12),
        round((q1 + 2 * median + q3) / 4, 12),
        round((q3 - q1) / (q3 + q1), 12) if q3 + q1 else 0.0,
        round(tukey_low, 12), round(tukey_high, 12),
        round(extreme_low, 12), round(extreme_high, 12),
        sum(1 for f in fs if f < tukey_low), sum(1 for f in fs if f > tukey_high),
        sum(1 for f in fs if f < extreme_low), sum(1 for f in fs if f > extreme_high),
        sorted(k for k, v in freq.items() if v < tukey_low),
        sorted(k for k, v in freq.items() if v > tukey_high), top)


class TestHwInterfaceCheckIdentInterquartile(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.q1, cls.median, cls.q3, cls.iqr, cls.midhinge,
         cls.trimean, cls.qcd, cls.tukey_low, cls.tukey_high,
         cls.extreme_low, cls.extreme_high, cls.tukey_below, cls.tukey_above,
         cls.extreme_below, cls.extreme_above, cls.outliers_below,
         cls.outliers_above, cls.top_shares) = _profile(cls.freq)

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

    def test_quartiles(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.q1, 1.0)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.q3, 4.0)
        self.assertEqual(self.iqr, 3.0)
        self.assertEqual(self.midhinge, 2.5)
        self.assertEqual(self.trimean, 2.25)
        self.assertEqual(self.qcd, 0.6)

    def test_fences_outliers_top_bottom_and_fof(self):
        self.assertEqual(self.tukey_low, -3.5)
        self.assertEqual(self.tukey_high, 8.5)
        self.assertEqual(self.extreme_low, -8.0)
        self.assertEqual(self.extreme_high, 13.0)
        self.assertEqual(self.tukey_below, 0)
        self.assertEqual(self.tukey_above, 3)
        self.assertEqual(self.extreme_below, 0)
        self.assertEqual(self.extreme_above, 2)
        self.assertEqual(self.outliers_below, [])
        self.assertEqual(self.outliers_above, ['append', 'errors', 'get'])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_interquartile_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-interquartile" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
