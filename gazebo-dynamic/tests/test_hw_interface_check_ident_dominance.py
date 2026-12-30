"""Identifier-dominance parity for hw_interface_check.py (Issue #4999, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n
(0.0 if n==0), median type-7 Q(0.5), population std.
Indices: Berger-Parker d=fmax/N; Simpson lambda=sum(p_i^2);
Gini-Simpson 1-lambda; inverse Simpson 1/lambda; Brillouin
HB=(ln(N!)-sum(ln(f_i!)))/N via math.lgamma; Margalef (n-1)/ln(N);
Menhinick n/sqrt(N); McIntosh U=sqrt(sum(f_i^2)), diversity
(N-U)/(N-sqrt(N)). Each 0.0 if denominator 0/undefined (N<=1 for
Margalef/McIntosh diversity). Ratios d/mu, lambda*n, HB/ln(n),
(1-lambda)/d, U/N, U/sqrt(N) (0.0 if denominator 0); floats 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-dominance anchors in Markdown.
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
        return ([0.0] * 9, 0.0, 0.0, 0.0, [0.0] * 6,
                [[] for _ in range(3)], [0] * 3, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    d = max(fs) / total if total else 0.0
    lam = sum((f / total) ** 2 for f in fs) if total else 0.0
    gini = 1 - lam if total else 0.0
    inv = 1 / lam if lam else 0.0
    hb = ((math.lgamma(total + 1)
           - sum(math.lgamma(f + 1) for f in fs)) / total) if total else 0.0
    marg = (n - 1) / math.log(total) if total > 1 else 0.0
    men = n / math.sqrt(total) if total else 0.0
    u = math.sqrt(sum(f * f for f in fs))
    mcdiv = ((total - u) / (total - math.sqrt(total))
             if total > 1 and (total - math.sqrt(total)) != 0 else 0.0)
    indices = [d, lam, gini, inv, hb, marg, men, u, mcdiv]
    ratios = [d / mu if mu else 0.0, lam * n,
              hb / math.log(n) if n > 1 else 0.0,
              gini / d if d else 0.0, u / total if total else 0.0,
              u / math.sqrt(total) if total else 0.0]
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return ([r(x) for x in indices], r(mu), r(med), r(s),
            [r(x) for x in ratios], lists,
            [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentDominance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.indices, cls.mean, cls.median, cls.pop_std, cls.ratios,
         cls.lists, cls.counts, cls.top_shares) = _profile(cls.freq)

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

    def test_dominance_profile(self):
        self.assertEqual(self.indices, [0.08, 0.03045, 0.96955, 32.840722495895, 3.37320937046, 10.94687161743, 4.171930009001, 34.89985673323, 0.888314001782])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.ratios, [0.0236, 1.79655, 0.827266313765, 12.119375, 0.174499283666, 2.467792535851])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_dominance_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-dominance" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
