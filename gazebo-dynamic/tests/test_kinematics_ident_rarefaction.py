"""Identifier-rarefaction parity for kinematics.py (Issue #5090, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Sample sizes: sorted unique m in {1,2,3,5,10,25,50,floor(N/4),
floor(N/2),floor(3N/4),N} with 1<=m<=N (empty if N==0).
q_i=C(N-f_i,m)/C(N,m) (C(a,b)=0 if a<b or a<0), computed by the stable
product prod_k (a-k)/(N-k); E[S_m]=sum_i(1-q_i);
Heck Var(S_m)=sum_i q_i(1-q_i)+2*sum_{i<j}(q_ij-q_i*q_j),
q_ij=C(N-f_i-f_j,m)/C(N,m), grouped by equal frequencies;
sd=sqrt(max(Var,0)). Rows pin [m,E,Var,sd,E/n,E/m,increment vs prev m]
(0.0 increment for first m), floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-rarefaction anchors in Markdown.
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

def _q(a, total, m):
    # C(a,m)/C(total,m); 0 if a<m or a<0, stable product form
    if a < m or a < 0:
        return 0.0
    out = 1.0
    for k in range(m):
        out *= (a - k) / (total - k)
    return out


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    if n == 0 or total == 0:
        return ([], 0.0, 0.0, 0.0, [[] for _ in range(3)], [0] * 3,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    fof = collections.Counter(fs)
    ms = sorted({m for m in (1, 2, 3, 5, 10, 25, 50, total // 4,
                             total // 2, (3 * total) // 4, total)
                 if 1 <= m <= total})
    rows = []
    prev = None
    for m in ms:
        qf = {f: _q(total - f, total, m) for f in fof}
        expected = sum(c * (1 - qf[f]) for f, c in fof.items())
        var = sum(c * qf[f] * (1 - qf[f]) for f, c in fof.items())
        pair = 0.0
        items = sorted(fof.items())
        for i, (f, c) in enumerate(items):
            if c > 1:
                pair += (c * (c - 1) / 2) * (_q(total - 2 * f, total, m)
                                              - qf[f] * qf[f])
            for g, d in items[i + 1:]:
                pair += c * d * (_q(total - f - g, total, m)
                                 - qf[f] * qf[g])
        var += 2 * pair
        if abs(var) < 1e-12:
            var = 0.0
        sd = math.sqrt(max(var, 0.0))
        inc = 0.0 if prev is None else expected - prev
        rows.append([m, r(expected), r(var), r(sd),
                     r(expected / n) if n else 0.0, r(expected / m), r(inc)])
        prev = expected
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (rows, r(mu), r(med), r(s), lists,
            [len(x) for x in lists], top)


class TestKinematicsIdentRarefaction(unittest.TestCase):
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

    def test_rarefaction_profile(self):
        self.assertEqual(self.rows, [[1, 1.0, 0.0, 0.0, 0.01724137931, 1.0, 0.0], [2, 1.966915422886, 0.031989987871, 0.178857451261, 0.033912334877, 0.983457711443, 0.966915422886], [3, 2.903244581115, 0.092390432717, 0.303957945639, 0.050055941054, 0.967748193705, 0.936329158229], [5, 4.69290703772, 0.283677384947, 0.532613729589, 0.080912190306, 0.938581407544, 1.789662456605], [10, 8.764341016713, 1.020847235568, 1.01036985088, 0.151109327874, 0.876434101671, 4.071433978993], [25, 18.669884494731, 3.53112435689, 1.879128616378, 0.321894560254, 0.746795379789, 9.905543478018], [50, 30.71854694751, 5.971533627427, 2.443672160382, 0.529630119785, 0.61437093895, 12.048662452778], [100, 45.648202327412, 5.769090158856, 2.401893036514, 0.787037971162, 0.456482023274, 14.929655379902], [150, 53.686074215177, 2.981848820912, 1.726803063731, 0.925621969227, 0.357907161435, 8.037871887765], [201, 58.0, 0.0, 0.0, 1.0, 0.28855721393, 4.313925784823]])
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

    def test_no_documented_identifier_rarefaction_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-rarefaction" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
