"""Identifier-kurtosis parity for hw_interface_check.py (Issue #4759, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median type-7 Q(0.5); population central moments m2/m4, pop std s,
Pearson beta2, excess g2, adjusted Fisher G2, sqrt(beta2), m4/(s**4)
per Issue formulas/edge cases (n==0, m2==0, s==0, n<=3).
Below/equal/above mean by exact rational comparison f_i*n vs N.
Code-only divergence pinned: no identifier-kurtosis anchors in repo Markdown.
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
    m4 = sum((f - mu) ** 4 for f in fs) / n
    s = math.sqrt(m2)
    beta2 = m4 / (m2 ** 2) if m2 else 0.0
    g2 = beta2 - 3 if m2 else 0.0
    adj = ((n - 1) / ((n - 2) * (n - 3))) * ((n + 1) * g2 + 6) if n > 3 and m2 else 0.0
    sqrt_beta2 = math.sqrt(beta2) if m2 else 0.0
    via_s = m4 / (s ** 4) if s else 0.0
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    below = sorted(k for k, v in freq.items() if v * n < total)
    equal = sum(1 for v in freq.values() if v * n == total)
    above = sorted(k for k, v in freq.items() if v * n > total)
    return (
        round(mu, 12), round(median, 12), round(m2, 12), round(m4, 12),
        round(s, 12), round(beta2, 12), round(g2, 12), round(adj, 12),
        round(sqrt_beta2, 12), round(via_s, 12),
        len(below), equal, len(above), below, above, top)


class TestHwInterfaceCheckIdentKurtosis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.m2, cls.m4, cls.pop_std, cls.beta2,
         cls.g2, cls.G2, cls.sqrt_beta2, cls.beta2_via_s,
         cls.below, cls.equal, cls.above,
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

    def test_moments_and_kurtosis(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.m2, 9.153116920425)
        self.assertEqual(self.m4, 786.636071831152)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.beta2, 9.389356684895)
        self.assertEqual(self.g2, 6.389356684895)
        self.assertEqual(self.G2, 7.074862551201)
        self.assertEqual(self.sqrt_beta2, 3.064205718436)
        self.assertEqual(self.beta2_via_s, 9.389356684895)
        self.assertEqual(self.beta2_via_s, self.beta2)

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

    def test_no_documented_identifier_kurtosis_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-kurtosis" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
