"""Identifier-hill parity for kinematics.py (Issue #5120, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Hill numbers for q in {0,0.5,1,1.5,2,3,4,inf}:
^qD=(sum p_i^q)^(1/(1-q)) for q not in {1,inf}; ^0D=n;
^1D=exp(-sum p_i*ln(p_i)) (0.0 if n==0); ^infD=1/max(p_i) (0.0 if N==0).
Renyi H_q=ln(^qD) (0.0 if ^qD==0). Rows pin per q in order (inf as "inf"):
[q, ^qD, H_q, ^qD/n (0.0 if n==0), ^qD/^prevD (1.0 for q=0; 0.0 if prev 0)],
floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu.
Code-only divergence pinned: no identifier-hill anchors in Markdown.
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
    if n == 0 or total == 0:
        rows = [[q, 0.0, 0.0, 0.0, 1.0 if i == 0 else 0.0]
                for i, q in enumerate((0, 0.5, 1, 1.5, 2, 3, 4, "inf"))]
        return rows, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0]
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    ps = [f / total for f in fs]
    ds = []
    for q in (0, 0.5, 1, 1.5, 2, 3, 4, "inf"):
        if q == 0:
            d = float(n)
        elif q == 1:
            d = math.exp(-sum(p * math.log(p) for p in ps))
        elif q == "inf":
            d = 1.0 / max(ps)
        else:
            d = sum(p ** q for p in ps) ** (1.0 / (1.0 - q))
        ds.append(d)
    rows = []
    for i, (q, d) in enumerate(zip((0, 0.5, 1, 1.5, 2, 3, 4, "inf"), ds)):
        h = math.log(d) if d else 0.0
        ratio = 1.0 if i == 0 else (d / ds[i - 1] if ds[i - 1] else 0.0)
        rows.append([q, r(d), r(h), r(d / n), r(ratio)])
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return rows, r(mu), r(med), r(s), lists, [len(x) for x in lists], top


class TestKinematicsIdentHill(unittest.TestCase):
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

    def test_hill_profile(self):
        self.assertEqual(self.rows, [[0, 58.0, 4.060443010546, 1.0, 1.0], [0.5, 49.437501211003, 3.900709270024, 0.852370710535, 0.852370710535], [1, 40.875280085633, 3.710525481442, 0.704746208373, 0.826807162263], [1.5, 32.927028758025, 3.494293863287, 0.56770739238, 0.80554870056], [2, 26.388634879164, 3.27293342046, 0.454976463434, 0.801427759337], [3, 18.327063342924, 2.908378838592, 0.31598385074, 0.694505927527], [4, 14.571246817822, 2.679050190864, 0.251228393411, 0.795067193536], ['inf', 7.730769230769, 2.045208370038, 0.133289124668, 0.530549604123]])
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

    def test_no_documented_identifier_hill_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-hill" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
