"""Identifier-interquartile parity for log_triage.py (Issue #4701, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "log_triage.py"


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


class TestLogTriageIdentInterquartile(unittest.TestCase):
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
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 35)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['r'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])

    def test_quartiles(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.q1, 2.0)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.q3, 7.0)
        self.assertEqual(self.iqr, 5.0)
        self.assertEqual(self.midhinge, 4.5)
        self.assertEqual(self.trimean, 3.75)
        self.assertEqual(self.qcd, 0.555555555556)

    def test_fences_outliers_top_bottom_and_fof(self):
        self.assertEqual(self.tukey_low, -5.5)
        self.assertEqual(self.tukey_high, 14.5)
        self.assertEqual(self.extreme_low, -13.0)
        self.assertEqual(self.extreme_high, 22.0)
        self.assertEqual(self.tukey_below, 0)
        self.assertEqual(self.tukey_above, 10)
        self.assertEqual(self.extreme_below, 0)
        self.assertEqual(self.extreme_above, 5)
        self.assertEqual(self.outliers_below, [])
        self.assertEqual(self.outliers_above, ['DataError', 'anomalies', 'append', 'float', 'int', 'path', 'r', 'str', 'thresholds', 'triage'])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_interquartile_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-interquartile" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
