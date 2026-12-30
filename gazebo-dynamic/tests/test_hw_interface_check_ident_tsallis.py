"""Identifier-tsallis parity for hw_interface_check.py (Issue #5149, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Tsallis entropy for q in (0, 0.5, 1, 1.5, 2, 3, 4):
S_q=(1-sum p_i^q)/(q-1) for q!=1; S_1=-sum p_i*ln(p_i) (0.0 if n==0);
S_0=n-1 (0.0 if n==0). S_q,max=(1-n^(1-q))/(q-1) for q!=1, ln(n) for q==1
(0.0 if n<=1). Normalized S_q/S_q,max (0.0 if S_q,max==0).
D_q=(sum p_i^q)^(1/(1-q)) for q!=1, exp(S_1) for q==1, n for q==0
(0.0 if n==0). Rows pin per q in order:
[q, S_q, S_q,max, S_q/S_q,max, D_q, D_q/n (0.0 if n==0),
S_q-S_prev (0.0 for q=0)], floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu.
Code-only divergence pinned: no identifier-tsallis anchors in Markdown.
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
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    orders = (0, 0.5, 1, 1.5, 2, 3, 4)
    if n == 0 or total == 0:
        rows = [[q, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for q in orders]
        return rows, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0]
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    ps = [f / total for f in fs]
    rows = []
    prev = None
    for q in orders:
        if q == 0:
            sq = float(n - 1)
            smax = float(n - 1) if n > 1 else 0.0
            d = float(n)
        elif q == 1:
            sq = -sum(p * math.log(p) for p in ps)
            smax = math.log(n) if n > 1 else 0.0
            d = math.exp(sq)
        else:
            sp = sum(p ** q for p in ps)
            sq = (1.0 - sp) / (q - 1.0)
            smax = (1.0 - n ** (1.0 - q)) / (q - 1.0) if n > 1 else 0.0
            d = sp ** (1.0 / (1.0 - q))
        norm = sq / smax if smax else 0.0
        diff = 0.0 if prev is None else sq - prev
        prev = sq
        rows.append([q, r(sq), r(smax), r(norm), r(d), r(d / n), r(diff)])
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return rows, r(mu), r(med), r(s), lists, [len(x) for x in lists], top


class TestHwInterfaceCheckIdentTsallis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.rows, cls.mean, cls.median, cls.pop_std,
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

    def test_tsallis_profile(self):
        self.assertEqual(self.rows, [[0, 58.0, 58.0, 1.0, 59.0, 1.0, 0.0], [0.5, 12.254328659653, 13.362291495737, 0.917082871868, 50.796471384349, 0.860957142108, -45.745671340347], [1, 3.775581814646, 4.077537443906, 0.925946571083, 43.622881365092, 0.739370870595, -8.478746845006], [1.5, 1.674006372433, 1.739622178038, 0.962281576751, 37.639320103419, 0.637954578024, -2.101575442213], [2, 0.96955, 0.983050847458, 0.98626637931, 32.840722495895, 0.556622415185, -0.704456372433], [3, 0.499273125, 0.499856363114, 0.998833188578, 26.227393737983, 0.444532097254, -0.470276875], [4, 0.333303437083, 0.333331710318, 0.999915179884, 22.340214717489, 0.378647707076, -0.165969687917]])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_tsallis_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-tsallis" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
