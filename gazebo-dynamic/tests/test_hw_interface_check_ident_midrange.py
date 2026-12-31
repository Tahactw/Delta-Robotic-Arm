"""Identifier-midrange parity for hw_interface_check.py (Issue #4939, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
fmin=min f_i, fmax=max f_i (both 0 if n==0); midrange M=(fmin+fmax)/2,
range R=fmax-fmin, half-range H=R/2. Pin M-mu, M-median, ratios
R/mu, M/mu, H/mu, R/(fmax+fmin), M/(mu+median) (0.0 if denominator 0),
mu-H, mu+H, M-H, M+H; floats rounded 12dp. Lists f_i<M, f_i==M, f_i>M,
|f_i-M|<=H/2, |f_i-M|>H/2 use exact comparisons before rounding.
Code-only divergence pinned: no identifier-midrange anchors in repo Markdown.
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


def _q50(fs):
    if not fs:
        return 0.0
    h = (len(fs) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    r = lambda x: round(x, 12)
    if n == 0:
        return (0.0, 0.0, 0.0, 0, 0, 0.0, 0.0, 0.0, [0.0] * 2,
                [0.0] * 5, [0.0] * 4, [[] for _ in range(5)], [0] * 5,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    fmin, fmax = min(fs), max(fs)
    mid = (fmin + fmax) / 2
    rng = fmax - fmin
    half = rng / 2
    ratios = [rng / mu if mu else 0.0, mid / mu if mu else 0.0,
              half / mu if mu else 0.0,
              rng / (fmax + fmin) if (fmax + fmin) else 0.0,
              mid / (mu + med) if (mu + med) else 0.0]
    lists = [sorted(x for x, f in freq.items() if f < mid),
             sorted(x for x, f in freq.items() if f == mid),
             sorted(x for x, f in freq.items() if f > mid),
             sorted(x for x, f in freq.items() if abs(f - mid) <= half / 2),
             sorted(x for x, f in freq.items() if abs(f - mid) > half / 2)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), fmin, fmax, r(mid), r(float(rng)), r(half),
            [r(mid - mu), r(mid - med)], [r(x) for x in ratios],
            [r(mu - half), r(mu + half), r(mid - half), r(mid + half)],
            lists, [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentMidrange(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.fmin, cls.fmax,
         cls.midrange, cls.range_, cls.half_range, cls.diffs, cls.ratios,
         cls.bounds, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.freq)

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

    def test_midrange_profile(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.fmin, 1)
        self.assertEqual(self.fmax, 16)
        self.assertEqual(self.midrange, 8.5)
        self.assertEqual(self.range_, 15.0)
        self.assertEqual(self.half_range, 7.5)
        self.assertEqual(self.diffs, [5.110169491525, 6.5])
        self.assertEqual(self.ratios, [4.425, 2.5075, 2.2125, 0.882352941176, 1.577044025157])
        self.assertEqual(self.bounds, [-4.110169491525, 10.889830508475, 1.0, 16.0])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['EXPECTED', 'PID', 'Path', 'REQUIRED_SIGNALS', '__file__', '__name__', 'args', 'argv', 'bad', 'check', 'cols', 'contract', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'good', 'i', 'isfinite', 'isinstance', 'items', 'json', 'k', 'key', 'len', 'limits', 'list', 'loads', 'main', 'math', 'missing', 'names', 'parent', 'path', 'print', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'suction', 'sys', 'text', 'v', 'walk', 'want', 'x'], [], ['append', 'errors', 'get'], ['append', 'check', 'contract', 'key', 'limits', 'parent', 'path', 'v', 'want'], ['EXPECTED', 'PID', 'Path', 'REQUIRED_SIGNALS', '__file__', '__name__', 'args', 'argv', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'errors', 'exists', 'exit', 'file', 'float', 'freeze', 'get', 'good', 'i', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'print', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'suction', 'sys', 'text', 'walk', 'x']])
        self.assertEqual(self.counts, [56, 0, 3, 9, 50])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_midrange_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-midrange" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
