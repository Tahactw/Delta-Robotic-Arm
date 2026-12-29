"""Identifier-mtld parity for kinematics.py (Issue #5390, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
Sequence S, N=total, n=distinct, f_i freq, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std, floats rounded to 12dp.
MTLD threshold 0.72 forward on S and backward on reversed(S) per Issue:
full-factor count/lengths/mean/min/max, final partial t/distinct/TTR,
partial factor (1-TTR)/(1-0.72), total factors, MTLD=N/factors;
summary mean/abs-diff/backward-forward ratio from raw MTLD values.
MATTR windows (10,25,50,100): count/mean/min/max/median window TTR;
pairs MATTR(10)-MATTR(100) mean diff, MATTR(100)/MATTR(10) mean ratio.
HD-D s=min(42,N), p_i=1-C(N-f_i,s)/C(N,s) exact binomials (term 0.0
when N-f_i<s, p_i=0.0 when s==0), HD-D=sum(p_i)/s; per-id [id,f_i,p_i],
eligible (f_i>=3) p_i aggregate over rounded p_i, bands [0,0.25),
[0.25,0.5),[0.5,0.75),[0.75,1.0], top/bottom-10 eligible.
Zero identifier-mtld anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned, no anchors invented.
"""
import ast
import collections
import math
import pathlib
import unittest

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"
MD_ANCHORS = []

def _profile(seq, freq):
    total = len(seq); n = len(freq)
    def r(x):
        v = round(x, 12); return 0.0 if v == 0 else v
    def q(vals, p):
        if not vals: return 0.0
        s = sorted(vals); h = (len(s) - 1) * p
        lo, hi = math.floor(h), math.ceil(h)
        return s[lo] + (h - lo) * (s[hi] - s[lo])
    def mean(vals): return sum(vals) / len(vals) if vals else 0.0
    def pstd(vals, m=None):
        if not vals: return 0.0
        m = mean(vals) if m is None else m
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    def agg4(vals):
        if not vals: return [0.0, 0.0, 0.0, 0.0]
        return [r(mean(vals)), r(q(vals, 0.5)), r(min(vals)), r(max(vals))]
    # MTLD threshold 0.72, forward and backward; raw values rounded at pin.
    def mtld(tokens):
        lengths = []; t = 0; types = set()
        for tok in tokens:
            t += 1; types.add(tok)
            if t > 0 and len(types) / t <= 0.72:
                lengths.append(t); t = 0; types = set()
        if t > 0:
            pttr = len(types) / t
            partial = (1 - pttr) / (1 - 0.72)
        else:
            pttr = 0.0; partial = 0.0
        factors = len(lengths) + partial
        value = total / factors if total and factors else 0.0
        row = [len(lengths), lengths,
               r(mean(lengths)) if lengths else 0.0,
               r(min(lengths)) if lengths else 0.0,
               r(max(lengths)) if lengths else 0.0,
               t, len(types), r(pttr), r(partial), r(factors), r(value)]
        return row, value
    fwd, fwd_v = mtld(seq)
    bwd, bwd_v = mtld(list(reversed(seq)))
    mtld_rows = [fwd, bwd]
    mtld_summary = [r((fwd_v + bwd_v) / 2), r(abs(fwd_v - bwd_v)),
                    r(bwd_v / fwd_v) if fwd_v else 0.0]
    # MATTR windows.
    mattr_rows = []; mattr_means = {}
    for w in (10, 25, 50, 100):
        if w > total:
            mattr_rows.append([w, 0, 0.0, 0.0, 0.0, 0.0]); mattr_means[w] = 0.0
            continue
        ttrs = [len(set(seq[i:i + w])) / w for i in range(total - w + 1)]
        mattr_means[w] = mean(ttrs)
        mattr_rows.append([w, len(ttrs), r(mean(ttrs)), r(min(ttrs)),
                           r(max(ttrs)), r(q(ttrs, 0.5))])
    mattr_pairs = [r(mattr_means[10] - mattr_means[100]),
                   r(mattr_means[100] / mattr_means[10]) if mattr_means[10] else 0.0]
    # HD-D, s = min(42, N), exact binomials.
    s = min(42, total)
    def prob(f):
        if s == 0: return 0.0
        if total - f < s: return 1.0
        return 1 - math.comb(total - f, s) / math.comb(total, s)
    per_id = [[x, freq[x], r(prob(freq[x]))] for x in sorted(freq)]
    sum_p = sum(prob(f) for f in freq.values())
    hdd = [s, r(sum_p), r(sum_p / s) if s else 0.0]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    ps = [p[2] for p in elig]
    bands = [sorted(p[0] for p in elig if 0 <= p[2] < 0.25),
             sorted(p[0] for p in elig if 0.25 <= p[2] < 0.5),
             sorted(p[0] for p in elig if 0.5 <= p[2] < 0.75),
             sorted(p[0] for p in elig if 0.75 <= p[2] <= 1.0)]
    agg = [len(elig), agg4(ps)]
    top_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (p[2], p[0]))[:10]]
    ttr = r(n / total) if total else 0.0
    if n == 0 or total == 0:
        return (mtld_rows, mtld_summary, mattr_rows, mattr_pairs, hdd, per_id,
                singletons, exactly_two, eligible_ids,
                [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, bands, [len(x) for x in bands], top_elig, bot_elig,
                ttr, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q(fs, 0.5); sd = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (mtld_rows, mtld_summary, mattr_rows, mattr_pairs, hdd, per_id,
            singletons, exactly_two, eligible_ids,
            [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, bands, [len(x) for x in bands], top_elig, bot_elig,
            ttr, r(mu), r(med), r(sd), lists, [len(x) for x in lists], top)


def _ids():
    tree = ast.parse(TARGET.read_text())
    out = []
    for idx, node in enumerate(ast.walk(tree)):
        v = None
        if isinstance(node, ast.Name):
            v = node.id
        elif isinstance(node, ast.arg):
            v = node.arg
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            v = node.name
        elif isinstance(node, ast.Attribute):
            v = node.attr
        elif isinstance(node, ast.keyword) and node.arg is not None:
            v = node.arg
        if v is not None:
            out.append((getattr(node, "lineno", 0), getattr(node, "col_offset", 0), idx, v))
    return [v for _, _, _, v in sorted(out)]


class TestKinematicsIdentMtld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.mtld_rows, cls.mtld_summary, cls.mattr_rows, cls.mattr_pairs,
         cls.hdd, cls.per_id, cls.singletons, cls.exactly_two,
         cls.eligible_ids, cls.elig_counts, cls.agg, cls.bands,
         cls.band_counts, cls.top_elig, cls.bot_elig, cls.ttr, cls.mean,
         cls.median, cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 201)
        self.assertEqual(len(self.freq), 58)
        self.assertEqual(max(self.freq.values()), 26)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 26), ['np'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.ttr, 0.28855721393)
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_rankings(self):
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        bottom = sorted(self.freq.items(), key=lambda kv: (kv[1], kv[0]))
        self.assertEqual(ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])

    def test_mtld(self):
        self.assertEqual(self.mtld_rows, [[13, [21, 3, 13, 17, 10, 23, 7, 20, 14, 12, 14, 19, 13], 14.307692307692, 3, 23, 15, 12, 0.8, 0.714285714286, 13.714285714286, 14.65625], [13, [20, 28, 6, 19, 2, 9, 10, 14, 13, 21, 19, 10, 20], 14.692307692308, 2, 28, 10, 10, 1.0, 0.0, 13.0, 15.461538461538]])
        self.assertEqual(self.mtld_summary, [15.058894230769, 0.805288461538, 1.054945054945])

    def test_mattr(self):
        self.assertEqual(self.mattr_rows, [[10, 192, 0.8015625, 0.5, 1.0, 0.8], [25, 177, 0.628700564972, 0.52, 0.76, 0.64], [50, 152, 0.493947368421, 0.38, 0.56, 0.5], [100, 102, 0.389705882353, 0.34, 0.46, 0.38]])
        self.assertEqual(self.mattr_pairs, [0.411856617647, 0.486182777204])

    def test_hdd_eligible_anchors(self):
        self.assertEqual(self.hdd, [42, 27.312454003875, 0.650296523902])
        self.assertEqual(self.per_id, [['A', 4, 0.611550879681], ['L1', 4, 0.611550879681], ['L2', 3, 0.506968424211], ['L2e', 2, 0.375074626866], ['PHIS', 3, 0.506968424211], ['Rb', 2, 0.375074626866], ['Rp', 3, 0.506968424211], ['S', 3, 0.506968424211], ['ValueError', 5, 0.694367443404], ['ZB', 2, 0.375074626866], ['__name__', 1, 0.208955223881], ['a', 3, 0.506968424211], ['abs', 1, 0.208955223881], ['all', 2, 0.375074626866], ['append', 2, 0.375074626866], ['arctan2', 1, 0.208955223881], ['array', 9, 0.884499841681], ['asarray', 1, 0.208955223881], ['b', 3, 0.506968424211], ['base', 3, 0.506968424211], ['c', 3, 0.506968424211], ['cands', 2, 0.375074626866], ['cos', 3, 0.506968424211], ['d', 4, 0.611550879681], ['deg2rad', 1, 0.208955223881], ['dt', 3, 0.506968424211], ['du', 5, 0.694367443404], ['dz', 5, 0.694367443404], ['e', 4, 0.611550879681], ['elbows', 3, 0.506968424211], ['enumerate', 1, 0.208955223881], ['float', 1, 0.208955223881], ['h', 2, 0.375074626866], ['h2', 5, 0.694367443404], ['i', 3, 0.506968424211], ['ik', 2, 0.375074626866], ['isfinite', 2, 0.375074626866], ['key', 1, 0.208955223881], ['linalg', 1, 0.208955223881], ['max', 3, 0.506968424211], ['negb', 2, 0.375074626866], ['norm', 1, 0.208955223881], ['np', 26, 0.998594595018], ['p', 15, 0.974319081163], ['perp', 3, 0.506968424211], ['phi', 8, 0.852373969831], ['print', 2, 0.375074626866], ['q', 2, 0.375074626866], ['qs', 6, 0.759860134103], ['r2', 5, 0.694367443404], ['rad2deg', 1, 0.208955223881], ['round', 2, 0.375074626866], ['shape', 1, 0.208955223881], ['sin', 3, 0.506968424211], ['sqrt', 2, 0.375074626866], ['t', 2, 0.375074626866], ['u', 7, 0.811582566758], ['v', 2, 0.375074626866]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.626793242915, 0.559259651946, 0.506968424211, 0.998594595018]])
        self.assertEqual(self.bands, [[], [], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'r2', 'sin'], ['array', 'np', 'p', 'phi', 'qs', 'u']])
        self.assertEqual(self.band_counts, [0, 0, 24, 6])
        self.assertEqual(self.top_elig, [['np', 26, 0.998594595018], ['p', 15, 0.974319081163], ['array', 9, 0.884499841681], ['phi', 8, 0.852373969831], ['u', 7, 0.811582566758], ['qs', 6, 0.759860134103], ['ValueError', 5, 0.694367443404], ['du', 5, 0.694367443404], ['dz', 5, 0.694367443404], ['h2', 5, 0.694367443404]])
        self.assertEqual(self.bot_elig, [['L2', 3, 0.506968424211], ['PHIS', 3, 0.506968424211], ['Rp', 3, 0.506968424211], ['S', 3, 0.506968424211], ['a', 3, 0.506968424211], ['b', 3, 0.506968424211], ['base', 3, 0.506968424211], ['c', 3, 0.506968424211], ['cos', 3, 0.506968424211], ['dt', 3, 0.506968424211]])
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-mtld" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
