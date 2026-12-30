"""Identifier-evenness parity for hw_interface_check.py (Issue #5059, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Indices: H=-sum(p_i ln p_i), Hmax=ln(n), Pielou J=H/Hmax,
Heip=(exp(H)-1)/(n-1), Buzas-Gibson=exp(H)/n,
Alatalo=((1/sum(p_i^2))-1)/(exp(H)-1),
Brillouin HB=(lgamma(N+1)-sum(lgamma(f_i+1)))/N,
HBmax=(lgamma(N+1)-r*lgamma(q+1)-(n-r)*lgamma(q))/N, q=N//n, r=N-q*n,
E_HB=HB/HBmax, lambda=sum(p_i^2), D2=1/lambda, E_D=D2/n, exp(H).
Each 0.0 if denominator 0/undefined (n<=1 J/Heip, exp(H)==1 Alatalo,
N==0 HB). Diffs J-BuzasGibson, J-Heip, E_HB-J, E_D-J; floats 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-evenness anchors in Markdown.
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
        return ([0.0] * 13, 0.0, 0.0, 0.0, [0.0] * 4,
                [[] for _ in range(3)], [0] * 3, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    ps = [f / total for f in fs] if total else []
    h = -sum(p * math.log(p) for p in ps) if total else 0.0
    hmax = math.log(n) if n > 0 else 0.0
    j = h / hmax if n > 1 and hmax else 0.0
    exp_h = math.exp(h) if total else 0.0
    heip = (exp_h - 1) / (n - 1) if n > 1 else 0.0
    bg = exp_h / n if n else 0.0
    lam = sum(p * p for p in ps)
    d2 = 1 / lam if lam else 0.0
    alatalo = (d2 - 1) / (exp_h - 1) if exp_h != 1 else 0.0
    hb = (math.lgamma(total + 1)
          - sum(math.lgamma(f + 1) for f in fs)) / total if total else 0.0
    q = total // n
    rem = total - q * n
    hbmax = (math.lgamma(total + 1) - rem * math.lgamma(q + 1)
             - (n - rem) * math.lgamma(q)) / total if total and q > 0 else 0.0
    e_hb = hb / hbmax if hbmax else 0.0
    e_d = d2 / n if n else 0.0
    indices = [h, hmax, j, heip, bg, alatalo, hb, hbmax, e_hb, lam, d2, e_d, exp_h]
    diffs = [j - bg, j - heip, e_hb - j, e_d - j]
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return ([r(x) for x in indices], r(mu), r(med), r(s),
            [r(x) for x in diffs], lists, [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentEvenness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.indices, cls.mean, cls.median, cls.pop_std, cls.diffs,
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

    def test_evenness_profile(self):
        self.assertEqual(self.indices, [3.775581814646, 4.077537443906, 0.925946571083, 0.734877264915, 0.739370870595, 0.74703355278, 3.37320937046, 3.9853411045, 0.846404180222, 0.03045, 32.840722495895, 0.556622415185, 43.622881365092])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.diffs, [0.186575700488, 0.191069306167, -0.079542390861, -0.369324155898])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_evenness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-evenness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
