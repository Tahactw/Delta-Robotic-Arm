"""Identifier-tsallis parity for kinematics.py (Issue #5150, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"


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


class TestKinematicsIdentTsallis(unittest.TestCase):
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
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 26)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['np'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])

    def test_tsallis_profile(self):
        self.assertEqual(self.rows, [[0, 57.0, 57.0, 1.0, 58.0, 1.0, 0.0], [0.5, 12.062361282658, 13.231546211728, 0.91163656081, 49.437501211003, 0.852370710535, -44.937638717342], [1, 3.710525481442, 4.060443010546, 0.913822819777, 40.875280085633, 0.704746208373, -8.351835801217], [1.5, 1.651459119355, 1.737387134281, 0.950541814642, 32.927028758025, 0.56770739238, -2.059066362087], [2, 0.962104898394, 0.98275862069, 0.978983931699, 26.388634879164, 0.454976463434, -0.689354220961], [3, 0.498511378653, 0.49985136742, 0.997319225565, 18.327063342924, 0.31598385074, -0.463593519741], [4, 0.333225590448, 0.333331624913, 0.999681894975, 14.571246817822, 0.251228393411, -0.165285788205]])
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_tsallis_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-tsallis" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
