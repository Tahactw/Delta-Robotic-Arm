"""Identifier-winsorized parity for kinematics.py (Issue #4820, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median type-7 Q(0.5). For alpha in 0.05/0.10/0.25, k=floor(alpha*n);
n==0 or k==0 edge per Issue (winsorized/trimmed mean=mu, winsorized
variance=population variance, thresholds 0.0, clipped counts/lists empty).
Otherwise L=f_(k+1), U=f_(n-k) (1-indexed sorted frequencies),
w_i=min(max(f_i,L),U), trimmed mean over f_(k+1)..f_(n-k).
Code-only divergence pinned: no identifier-winsorized anchors in repo Markdown.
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
    r = lambda x: round(x, 12)
    if n == 0:
        alphas = [dict(alpha=a, k=0, low=0.0, high=0.0, wins_mean=0.0,
                       wins_var=0.0, wins_std=0.0, trimmed_mean=0.0,
                       wins_ratio=0.0, trim_ratio=0.0, below_low=0,
                       equal_low=0, above_high=0, equal_high=0,
                       below_ids=[], above_ids=[])
                  for a in (0.05, 0.10, 0.25)]
        return 0.0, 0.0, 0.0, alphas, [0.0, 0.0, 0.0]
    mu = total / n
    fs = sorted(freq.values())
    var = sum((f - mu) ** 2 for f in fs) / n
    s = math.sqrt(var)
    alphas = []
    for alpha in (0.05, 0.10, 0.25):
        k = math.floor(alpha * n)
        if k == 0:
            alphas.append(dict(
                alpha=alpha, k=0, low=0.0, high=0.0, wins_mean=r(mu),
                wins_var=r(var), wins_std=r(s), trimmed_mean=r(mu),
                wins_ratio=r(mu / mu) if mu else 0.0,
                trim_ratio=r(mu / mu) if mu else 0.0, below_low=0,
                equal_low=0, above_high=0, equal_high=0,
                below_ids=[], above_ids=[]))
            continue
        low, high = fs[k], fs[n - k - 1]
        w = [min(max(f, low), high) for f in fs]
        wm = sum(w) / n
        wv = sum((x - wm) ** 2 for x in w) / n
        trimmed = sum(fs[k:n - k]) / (n - 2 * k)
        below = sorted(x for x, f in freq.items() if f < low)
        above = sorted(x for x, f in freq.items() if f > high)
        alphas.append(dict(
            alpha=alpha, k=k, low=r(float(low)), high=r(float(high)),
            wins_mean=r(wm), wins_var=r(wv), wins_std=r(math.sqrt(wv)),
            trimmed_mean=r(trimmed),
            wins_ratio=r(wm / mu) if mu else 0.0,
            trim_ratio=r(trimmed / mu) if mu else 0.0,
            below_low=len(below), equal_low=sum(1 for f in fs if f == low),
            above_high=len(above), equal_high=sum(1 for f in fs if f == high),
            below_ids=below, above_ids=above))
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return r(mu), r(_q50(fs)), r(s), alphas, top


class TestKinematicsIdentWinsorized(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std,
         cls.alphas, cls.top_shares) = _profile(cls.freq)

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

    def test_mean_median_std_top_shares(self):
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_winsorized_profile_top_bottom_fof(self):
        self.assertEqual(self.alphas, [{'alpha': 0.05, 'k': 2, 'low': 1.0, 'high': 9.0, 'wins_mean': 3.068965517241, 'wins_var': 4.236623067776, 'wins_std': 2.058305873231, 'trimmed_mean': 2.925925925926, 'wins_ratio': 0.885572139303, 'trim_ratio': 0.844297033352, 'below_low': 0, 'equal_low': 12, 'above_high': 2, 'equal_high': 1, 'below_ids': [], 'above_ids': ['np', 'p']}, {'alpha': 0.1, 'k': 5, 'low': 1.0, 'high': 6.0, 'wins_mean': 2.862068965517, 'wins_var': 2.429250891795, 'wins_std': 1.558605431723, 'trimmed_mean': 2.729166666667, 'wins_ratio': 0.825870646766, 'trim_ratio': 0.787520729685, 'below_low': 0, 'equal_low': 12, 'above_high': 5, 'equal_high': 1, 'below_ids': [], 'above_ids': ['array', 'np', 'p', 'phi', 'u']}, {'alpha': 0.25, 'k': 14, 'low': 2.0, 'high': 4.0, 'wins_mean': 2.775862068966, 'wins_var': 0.691141498216, 'wins_std': 0.831349203534, 'trimmed_mean': 2.566666666667, 'wins_ratio': 0.800995024876, 'trim_ratio': 0.740630182421, 'below_low': 12, 'equal_low': 16, 'above_high': 11, 'equal_high': 4, 'below_ids': ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'], 'above_ids': ['ValueError', 'array', 'du', 'dz', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u']}])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_winsorized_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-winsorized" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
