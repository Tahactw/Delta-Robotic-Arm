"""Identifier-mode parity for kinematics.py (Issue #4970, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
c(v)=#distinct identifiers with f_i==v over observed v. Modal values
maximize c(v), antimodal minimize c(v), sorted ascending; primary mode
m / antimode a = smallest such value (0 if n==0). Pin m, a, c(m), c(a),
counts of modal/antimodal values, modal/antimode shares, m-mu, m-median,
a-mu, ratios m/a, m/mu, a/mu, c(m)/c(a), (m-a)/mu, m/(mu+median)
(0.0 if denominator 0); floats rounded 12dp, exact comparisons first.
Lists f_i==m, f_i==a, f_i<m, f_i==m, f_i>m (empty if n==0).
Code-only divergence pinned: no identifier-mode anchors in repo Markdown.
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
        return (0.0, 0.0, 0.0, [], [], 0, 0, 0, 0, 0, 0, 0.0, 0.0,
                [0.0] * 3, [0.0] * 6, [[] for _ in range(5)], [0] * 3,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    c = collections.Counter(fs)
    cmax, cmin = max(c.values()), min(c.values())
    modal = sorted(v for v in c if c[v] == cmax)
    anti = sorted(v for v in c if c[v] == cmin)
    m, a = modal[0], anti[0]
    cm, ca = c[m], c[a]
    ratios = [m / a if a else 0.0, m / mu if mu else 0.0,
              a / mu if mu else 0.0, cm / ca if ca else 0.0,
              (m - a) / mu if mu else 0.0,
              m / (mu + med) if (mu + med) else 0.0]
    lists = [sorted(x for x, f in freq.items() if f == m),
             sorted(x for x, f in freq.items() if f == a),
             sorted(x for x, f in freq.items() if f < m),
             sorted(x for x, f in freq.items() if f == m),
             sorted(x for x, f in freq.items() if f > m)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), modal, anti, m, a, cm, ca,
            len(modal), len(anti), r(cm / n), r(ca / n),
            [r(m - mu), r(m - med), r(a - mu)], [r(x) for x in ratios],
            lists, [len(lists[2]), len(lists[3]), len(lists[4])], top)


class TestKinematicsIdentMode(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.modal_values,
         cls.antimodal_values, cls.mode, cls.antimode, cls.modal_count,
         cls.antimode_count, cls.n_modal, cls.n_antimodal,
         cls.modal_share, cls.antimode_share, cls.diffs, cls.ratios,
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

    def test_mode_profile(self):
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.modal_values, [2])
        self.assertEqual(self.antimodal_values, [6, 7, 8, 9, 15, 26])
        self.assertEqual(self.mode, 2)
        self.assertEqual(self.antimode, 6)
        self.assertEqual(self.modal_count, 16)
        self.assertEqual(self.antimode_count, 1)
        self.assertEqual(self.n_modal, 1)
        self.assertEqual(self.n_antimodal, 6)
        self.assertEqual(self.modal_share, 0.275862068966)
        self.assertEqual(self.antimode_share, 0.01724137931)
        self.assertEqual(self.diffs, [-1.465517241379, -1.0, 2.534482758621])
        self.assertEqual(self.ratios, [0.333333333333, 0.577114427861, 1.731343283582, 16.0, -1.154228855721, 0.309333333333])
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'], ['qs'], ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'], ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u']])
        self.assertEqual(self.counts, [12, 16, 30])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_mode_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-mode" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
