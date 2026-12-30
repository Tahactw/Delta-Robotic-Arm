"""Identifier-recurrence parity for kinematics.py (Issue #5300, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
x[0..N-1] ordered sequence, N=total, n=distinct, f_i freq, p_i=f_i/N
(0.0 if N==0), mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
R[i][j]=1 iff x[i]==x[j]. RP=sum f_i^2, RR=RP/N^2, off-diagonal RP-N and
(RP-N)/(N*(N-1)), expected sum p_i^2, ratio RR/sum p_i^2 (0.0 guards per
Issue); floats rounded to 12 decimal places.
Diagonal lines: maximal (i,j),(i+1,j+1),... runs, offset j-i!=0, length>=2;
full length distribution, lines, points, DET, Lmean, Lmax, DIV=1/Lmax,
ENTR=-sum q_l ln q_l. Vertical lines: per column j maximal consecutive-i
runs with R[i][j]==1, i<j and i>j separate (diagonal excluded/splits),
length>=2; full distribution, lines, points, LAM, TT, Vmax.
Lag profile d=1..20 (d<N): match count/rate, max/min-rate lag (smallest
tie) or None. Per identifier [id, f_i, f_i^2, f_i^2/RP]; singleton /
exactly-two / eligible (f_i>=3) lists+counts; eligible aggregates, share
bands, top/bottom-10 eligible per Issue.
Zero identifier-recurrence anchors in repo Markdown (code search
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
    def q50(vals):
        if not vals: return 0.0
        s = sorted(vals); h = (len(s) - 1) * 0.5
        lo, hi = math.floor(h), math.ceil(h)
        return s[lo] + (h - lo) * (s[hi] - s[lo])
    def mean(vals): return sum(vals) / len(vals) if vals else 0.0
    def pstd(vals, m=None):
        if not vals: return 0.0
        m = mean(vals) if m is None else m
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    def agg4(vals):
        if not vals: return [0.0, 0.0, 0.0, 0.0]
        return [r(mean(vals)), r(q50(vals)), r(min(vals)), r(max(vals))]
    RP = sum(f * f for f in freq.values())
    RR = RP / (total * total) if total else 0.0
    off = RP - total
    off_rate = off / (total * (total - 1)) if total >= 2 else 0.0
    exp_rr = sum((f / total) ** 2 for f in freq.values()) if total else 0.0
    ratio = RR / exp_rr if exp_rr else 0.0
    rec = [RP, r(RR), off, r(off_rate), r(exp_rr), r(ratio)]
    pos = {}
    for i, x in enumerate(seq): pos.setdefault(x, []).append(i)
    # Diagonal lines: offset d=j-i !=0; points where seq[i]==seq[i+d].
    # For each offset, maximal consecutive i runs; length>=2.
    diag_dist = collections.Counter()
    for d in range(-(total - 1), total):
        if d == 0: continue
        run = 0
        lo = max(0, -d); hi = min(total, total - d)
        for i in range(lo, hi):
            if seq[i] == seq[i + d]: run += 1
            else:
                if run >= 2: diag_dist[run] += 1
                run = 0
        if run >= 2: diag_dist[run] += 1
    diag_dist = {k: diag_dist[k] for k in sorted(diag_dist)}
    d_lines = sum(diag_dist.values()); d_points = sum(k * v for k, v in diag_dist.items())
    DET = d_points / off if off else 0.0
    Lmean = d_points / d_lines if d_lines else 0.0
    Lmax = max(diag_dist) if diag_dist else 0
    DIV = 1 / Lmax if Lmax else 0.0
    ENTR = -sum((v / d_lines) * math.log(v / d_lines) for v in diag_dist.values()) if d_lines else 0.0
    diag = [diag_dist, d_lines, d_points, r(DET), r(Lmean), Lmax, r(DIV), r(ENTR)]
    # Vertical lines: column j, runs of i with seq[i]==seq[j], i!=j splits.
    vert_dist = collections.Counter()
    for j in range(total):
        for seg_lo, seg_hi in ((0, j), (j + 1, total)):
            run = 0
            for i in range(seg_lo, seg_hi):
                if seq[i] == seq[j]: run += 1
                else:
                    if run >= 2: vert_dist[run] += 1
                    run = 0
            if run >= 2: vert_dist[run] += 1
    vert_dist = {k: vert_dist[k] for k in sorted(vert_dist)}
    v_lines = sum(vert_dist.values()); v_points = sum(k * v for k, v in vert_dist.items())
    LAM = v_points / off if off else 0.0
    TT = v_points / v_lines if v_lines else 0.0
    Vmax = max(vert_dist) if vert_dist else 0
    vert = [vert_dist, v_lines, v_points, r(LAM), r(TT), Vmax]
    lags = []
    for d in range(1, 21):
        if d < total:
            c = sum(1 for i in range(total - d) if seq[i] == seq[i + d])
            lags.append([d, c, r(c / (total - d))])
    if lags:
        lag_max = min(lags, key=lambda t: (-t[2], t[0]))[0]
        lag_min = min(lags, key=lambda t: (t[2], t[0]))[0]
    else:
        lag_max = lag_min = None
    per_id = [[x, freq[x], freq[x] * freq[x], r(freq[x] * freq[x] / RP) if RP else 0.0] for x in sorted(freq)]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    elig_rp = sum(p[2] for p in elig)
    shares = [p[3] for p in elig]
    share_bands = [sorted(p[0] for p in elig if p[3] < 0.01),
                   sorted(p[0] for p in elig if 0.01 <= p[3] < 0.05),
                   sorted(p[0] for p in elig if 0.05 <= p[3] < 0.10),
                   sorted(p[0] for p in elig if p[3] >= 0.10)]
    agg = [len(elig), elig_rp, r(elig_rp / RP) if RP else 0.0, agg4(shares)]
    top_elig = [[p[0], p[1], p[3]] for p in sorted(elig, key=lambda p: (-p[3], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[3]] for p in sorted(elig, key=lambda p: (p[3], p[0]))[:10]]
    if n == 0 or total == 0:
        return (rec, diag, vert, lags, lag_max, lag_min, per_id, singletons,
                exactly_two, eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, share_bands, [len(x) for x in share_bands], top_elig, bot_elig,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (rec, diag, vert, lags, lag_max, lag_min, per_id, singletons,
            exactly_two, eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, share_bands, [len(x) for x in share_bands], top_elig, bot_elig,
            r(mu), r(med), r(s), lists, [len(x) for x in lists], top)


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


class TestKinematicsIdentRecurrence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.rec, cls.diag, cls.vert, cls.lags, cls.lag_max, cls.lag_min,
         cls.per_id, cls.singletons, cls.exactly_two, cls.eligible_ids,
         cls.elig_counts, cls.agg, cls.share_bands, cls.share_band_counts,
         cls.top_elig, cls.bot_elig, cls.mean, cls.median, cls.pop_std,
         cls.lists, cls.counts, cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 201)
        self.assertEqual(len(self.freq), 58)
        self.assertEqual(max(self.freq.values()), 26)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 26), ['np'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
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

    def test_recurrence_lines_lags(self):
        self.assertEqual(self.rec, [1531, 0.037895101606, 1330, 0.033084577114, 0.037895101606, 1.0])
        self.assertEqual(self.diag, [{2: 128, 3: 20, 4: 4, 10: 2}, 154, 352, 0.264661654135, 2.285714285714, 10, 0.1, 0.570030582554])
        self.assertEqual(self.vert, [{2: 13}, 13, 26, 0.01954887218, 2.0, 2])
        self.assertEqual(self.lags, [[1, 2, 0.01], [2, 11, 0.05527638191], [3, 17, 0.085858585859], [4, 8, 0.040609137056], [5, 14, 0.071428571429], [6, 13, 0.066666666667], [7, 13, 0.067010309278], [8, 12, 0.062176165803], [9, 8, 0.041666666667], [10, 7, 0.03664921466], [11, 11, 0.057894736842], [12, 9, 0.047619047619], [13, 6, 0.031914893617], [14, 9, 0.048128342246], [15, 4, 0.021505376344], [16, 4, 0.021621621622], [17, 6, 0.032608695652], [18, 9, 0.049180327869], [19, 1, 0.005494505495], [20, 3, 0.016574585635]])
        self.assertEqual(self.lag_max, 3)
        self.assertEqual(self.lag_min, 19)

    def test_per_id_eligible(self):
        self.assertEqual(self.per_id, [['A', 4, 16, 0.010450685826], ['L1', 4, 16, 0.010450685826], ['L2', 3, 9, 0.005878510777], ['L2e', 2, 4, 0.002612671457], ['PHIS', 3, 9, 0.005878510777], ['Rb', 2, 4, 0.002612671457], ['Rp', 3, 9, 0.005878510777], ['S', 3, 9, 0.005878510777], ['ValueError', 5, 25, 0.016329196604], ['ZB', 2, 4, 0.002612671457], ['__name__', 1, 1, 0.000653167864], ['a', 3, 9, 0.005878510777], ['abs', 1, 1, 0.000653167864], ['all', 2, 4, 0.002612671457], ['append', 2, 4, 0.002612671457], ['arctan2', 1, 1, 0.000653167864], ['array', 9, 81, 0.052906596995], ['asarray', 1, 1, 0.000653167864], ['b', 3, 9, 0.005878510777], ['base', 3, 9, 0.005878510777], ['c', 3, 9, 0.005878510777], ['cands', 2, 4, 0.002612671457], ['cos', 3, 9, 0.005878510777], ['d', 4, 16, 0.010450685826], ['deg2rad', 1, 1, 0.000653167864], ['dt', 3, 9, 0.005878510777], ['du', 5, 25, 0.016329196604], ['dz', 5, 25, 0.016329196604], ['e', 4, 16, 0.010450685826], ['elbows', 3, 9, 0.005878510777], ['enumerate', 1, 1, 0.000653167864], ['float', 1, 1, 0.000653167864], ['h', 2, 4, 0.002612671457], ['h2', 5, 25, 0.016329196604], ['i', 3, 9, 0.005878510777], ['ik', 2, 4, 0.002612671457], ['isfinite', 2, 4, 0.002612671457], ['key', 1, 1, 0.000653167864], ['linalg', 1, 1, 0.000653167864], ['max', 3, 9, 0.005878510777], ['negb', 2, 4, 0.002612671457], ['norm', 1, 1, 0.000653167864], ['np', 26, 676, 0.441541476159], ['p', 15, 225, 0.146962769432], ['perp', 3, 9, 0.005878510777], ['phi', 8, 64, 0.041802743305], ['print', 2, 4, 0.002612671457], ['q', 2, 4, 0.002612671457], ['qs', 6, 36, 0.023514043109], ['r2', 5, 25, 0.016329196604], ['rad2deg', 1, 1, 0.000653167864], ['round', 2, 4, 0.002612671457], ['shape', 1, 1, 0.000653167864], ['sin', 3, 9, 0.005878510777], ['sqrt', 2, 4, 0.002612671457], ['t', 2, 4, 0.002612671457], ['u', 7, 49, 0.032005225343], ['v', 2, 4, 0.002612671457]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, 1455, 0.950359242325, [0.031678641411, 0.008164598302, 0.005878510777, 0.441541476159]])
        self.assertEqual(self.share_bands, [['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'ValueError', 'd', 'du', 'dz', 'e', 'h2', 'phi', 'qs', 'r2', 'u'], ['array'], ['np', 'p']])
        self.assertEqual(self.share_band_counts, [15, 12, 1, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.441541476159], ['p', 15, 0.146962769432], ['array', 9, 0.052906596995], ['phi', 8, 0.041802743305], ['u', 7, 0.032005225343], ['qs', 6, 0.023514043109], ['ValueError', 5, 0.016329196604], ['du', 5, 0.016329196604], ['dz', 5, 0.016329196604], ['h2', 5, 0.016329196604]])
        self.assertEqual(self.bot_elig, [['L2', 3, 0.005878510777], ['PHIS', 3, 0.005878510777], ['Rp', 3, 0.005878510777], ['S', 3, 0.005878510777], ['a', 3, 0.005878510777], ['b', 3, 0.005878510777], ['base', 3, 0.005878510777], ['c', 3, 0.005878510777], ['cos', 3, 0.005878510777], ['dt', 3, 0.005878510777]])

    def test_no_md_anchors(self):
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-recurrence" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
