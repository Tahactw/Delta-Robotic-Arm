"""Identifier-skewness parity for hw_interface_check.py (Issue #4729, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median type-7 Q(0.5); population central moments m2/m3, pop std s,
Fisher-Pearson g1, adjusted G1, Pearson second skewness, per Issue
formulas/edge cases (n==0, m2==0, s==0, n<=2). Below/equal/above mean
by exact rational comparison f_i*n vs N.
Code-only divergence pinned: no identifier-skewness anchors in repo Markdown.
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
        return (0.0,) * 10 + (0, 0, 0, [], [], [0.0] * 3)
    mu = total / n
    fs = sorted(freq.values())
    h = (n - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    median = fs[lo] + (h - lo) * (fs[hi] - fs[lo])
    m2 = sum((f - mu) ** 2 for f in fs) / n
    m3 = sum((f - mu) ** 3 for f in fs) / n
    s = math.sqrt(m2)
    g1 = m3 / (m2 ** 1.5) if m2 else 0.0
    adj = math.sqrt(n * (n - 1)) / (n - 2) * g1 if n > 2 and m2 else 0.0
    pearson = 3 * (mu - median) / s if s else 0.0
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    below = sorted(k for k, v in freq.items() if v * n < total)
    equal = sum(1 for v in freq.values() if v * n == total)
    above = sorted(k for k, v in freq.items() if v * n > total)
    return (
        round(mu, 12), round(median, 12), round(m2, 12), round(m3, 12),
        round(s, 12), round(g1, 12), round(adj, 12), round(pearson, 12),
        round(mu - median, 12),
        round((mu - median) / s, 12) if s else 0.0,
        len(below), equal, len(above), below, above, top)


class TestHwInterfaceCheckIdentSkewness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.m2, cls.m3, cls.pop_std, cls.g1, cls.G1,
         cls.pearson2, cls.mean_minus_median,
         cls.mean_minus_median_over_std, cls.below, cls.equal, cls.above,
         cls.below_ids, cls.above_ids, cls.top_shares) = _profile(cls.freq)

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

    def test_moments_and_skewness(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.m2, 9.153116920425)
        self.assertEqual(self.m3, 65.083723262846)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.g1, 2.350276048693)
        self.assertEqual(self.G1, 2.412037312271)
        self.assertEqual(self.pearson2, 1.378156667213)
        self.assertEqual(self.mean_minus_median, 1.389830508475)
        self.assertEqual(self.mean_minus_median_over_std, 0.459385555738)

    def test_mean_split_top_bottom_and_fof(self):
        self.assertEqual(self.below, 39)
        self.assertEqual(self.equal, 0)
        self.assertEqual(self.above, 20)
        self.assertEqual(self.below_ids, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text'])
        self.assertEqual(self.above_ids, ['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_skewness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-skewness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
