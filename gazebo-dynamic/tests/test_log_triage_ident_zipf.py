"""Identifier-zipf parity for log_triage.py (Issue #4521, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Rank by frequency descending, identifier ascending; x=ln(rank),
y=ln(frequency); OLS slope b, intercept a, exponent s=-b, Pearson r, R^2
per Issue formulas incl. edge cases.
Code-only divergence pinned: no identifier-zipf anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import statistics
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


def _zipf(freq):
    ranked = sorted(freq.items(), key=lambda kv: (-kv[1], kv[0]))
    n = len(ranked)
    total = sum(freq.values())
    xs = [math.log(r) for r in range(1, n + 1)]
    ys = [math.log(f) for _, f in ranked]
    mx = sum(xs) / n if n else 0.0
    my = sum(ys) / n if n else 0.0
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if n <= 1 or sxx == 0:
        b = 0.0
        a = math.log(max(freq.values())) if total > 0 else 0.0
    else:
        b = sxy / sxx
        a = my - b * mx
    r = sxy / math.sqrt(sxx * syy) if sxx and syy else 0.0
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    r2 = (1 - ss_res / syy) if syy else (1.0 if ss_res == 0 else 0.0)
    return ranked, a, b, -b, r, r2


class TestLogTriageIdentZipf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked, cls.a, cls.b, cls.s, cls.r, cls.r2 = _zipf(cls.freq)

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

    def test_mean_median_and_zipf_fit(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 5.135265700483)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3)
        self.assertEqual(round(self.b, 12), -0.844200199257)
        self.assertEqual(round(self.a, 12), 4.919465213813)
        self.assertEqual(round(self.s, 12), 0.844200199257)
        self.assertEqual(round(self.r, 12), -0.932358964735)
        self.assertEqual(round(self.r2, 12), 0.869293239122)

    def test_top10_predicted_and_frequency_of_frequencies(self):
        top10 = [
            (i + 1, ident, f, round(math.exp(self.a + self.b * math.log(i + 1)), 12))
            for i, (ident, f) in enumerate(self.ranked[:10])
        ]
        self.assertEqual(top10, [(1, 'r', 35, 136.929365668977), (2, 'triage', 31, 76.272330060755), (3, 'int', 29, 54.164001066659), (4, 'str', 26, 42.485176970441), (5, 'thresholds', 24, 35.190543904772), (6, 'anomalies', 22, 30.17040608188), (7, 'float', 20, 26.48894505573), (8, 'path', 19, 23.665073045126), (9, 'DataError', 16, 21.425199753289), (10, 'append', 15, 19.601820008506)])
        n = len(self.distinct)
        self.assertEqual(round(math.exp(self.a + self.b * math.log(n)), 12), 1.518287334475)
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_zipf_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-zipf" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
