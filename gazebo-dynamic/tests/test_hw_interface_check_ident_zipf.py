"""Identifier-zipf parity for hw_interface_check.py (Issue #4519, static, no sim).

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


class TestHwInterfaceCheckIdentZipf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked, cls.a, cls.b, cls.s, cls.r, cls.r2 = _zipf(cls.freq)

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

    def test_mean_median_and_zipf_fit(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 3.389830508475)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 2)
        self.assertEqual(round(self.b, 12), -0.784771659055)
        self.assertEqual(round(self.a, 12), 3.383024111959)
        self.assertEqual(round(self.s, 12), 0.784771659055)
        self.assertEqual(round(self.r, 12), -0.946038549287)
        self.assertEqual(round(self.r2, 12), 0.894988936737)

    def test_top10_predicted_and_frequency_of_frequencies(self):
        top10 = [
            (i + 1, ident, f, round(math.exp(self.a + self.b * math.log(i + 1)), 12))
            for i, (ident, f) in enumerate(self.ranked[:10])
        ]
        self.assertEqual(top10, [(1, 'get', 16, 29.459726050503), (2, 'errors', 15, 17.099715895998), (3, 'append', 9, 12.439343635787), (4, 'key', 8, 9.925424398807), (5, 'path', 8, 8.330994620501), (6, 'limits', 7, 7.220340126042), (7, 'v', 7, 6.397638743197), (8, 'contract', 6, 5.761151243425), (9, 'parent', 6, 5.252502003037), (10, 'want', 6, 4.835674333747)])
        n = len(self.distinct)
        self.assertEqual(round(math.exp(self.a + self.b * math.log(n)), 12), 1.200920429358)
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_zipf_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-zipf" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
