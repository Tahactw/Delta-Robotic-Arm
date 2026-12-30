"""Identifier-recurrence parity for hw_interface_check.py (Issue #5299, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentRecurrence(unittest.TestCase):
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
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_rankings(self):
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        bottom = sorted(self.freq.items(), key=lambda kv: (kv[1], kv[0]))
        self.assertEqual(ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])

    def test_recurrence_lines_lags(self):
        self.assertEqual(self.rec, [1218, 0.03045, 1018, 0.025577889447, 0.03045, 1.0])
        self.assertEqual(self.diag, [{2: 120, 3: 12, 4: 12, 5: 6, 6: 2, 8: 2}, 154, 382, 0.375245579568, 2.480519480519, 8, 0.125, 0.831368743541])
        self.assertEqual(self.vert, [{2: 88, 3: 1}, 89, 179, 0.17583497053, 2.011235955056, 3])
        self.assertEqual(self.lags, [[1, 15, 0.075376884422], [2, 13, 0.065656565657], [3, 7, 0.035532994924], [4, 21, 0.107142857143], [5, 13, 0.066666666667], [6, 17, 0.087628865979], [7, 18, 0.093264248705], [8, 10, 0.052083333333], [9, 16, 0.083769633508], [10, 7, 0.036842105263], [11, 20, 0.10582010582], [12, 6, 0.031914893617], [13, 11, 0.058823529412], [14, 8, 0.043010752688], [15, 17, 0.091891891892], [16, 13, 0.070652173913], [17, 7, 0.03825136612], [18, 4, 0.021978021978], [19, 2, 0.011049723757], [20, 7, 0.038888888889]])
        self.assertEqual(self.lag_max, 4)
        self.assertEqual(self.lag_min, 19)

    def test_per_id_eligible(self):
        self.assertEqual(self.per_id, [['EXPECTED', 2, 4, 0.00328407225], ['PID', 2, 4, 0.00328407225], ['Path', 4, 16, 0.013136288998], ['REQUIRED_SIGNALS', 2, 4, 0.00328407225], ['__file__', 3, 9, 0.007389162562], ['__name__', 1, 1, 0.000821018062], ['append', 9, 81, 0.066502463054], ['args', 4, 16, 0.013136288998], ['argv', 4, 16, 0.013136288998], ['bad', 2, 4, 0.00328407225], ['check', 5, 25, 0.02052545156], ['cols', 3, 9, 0.007389162562], ['contract', 6, 36, 0.029556650246], ['count', 1, 1, 0.000821018062], ['dict', 1, 1, 0.000821018062], ['dumps', 1, 1, 0.000821018062], ['e', 2, 4, 0.00328407225], ['ensure_ascii', 1, 1, 0.000821018062], ['enumerate', 1, 1, 0.000821018062], ['errors', 15, 225, 0.184729064039], ['exists', 2, 4, 0.00328407225], ['exit', 1, 1, 0.000821018062], ['file', 1, 1, 0.000821018062], ['float', 1, 1, 0.000821018062], ['freeze', 3, 9, 0.007389162562], ['get', 16, 256, 0.210180623974], ['good', 4, 16, 0.013136288998], ['i', 4, 16, 0.013136288998], ['isfinite', 1, 1, 0.000821018062], ['isinstance', 3, 9, 0.007389162562], ['items', 3, 9, 0.007389162562], ['json', 3, 9, 0.007389162562], ['k', 2, 4, 0.00328407225], ['key', 8, 64, 0.052545155993], ['len', 1, 1, 0.000821018062], ['limits', 7, 49, 0.040229885057], ['list', 1, 1, 0.000821018062], ['loads', 2, 4, 0.00328407225], ['main', 2, 4, 0.00328407225], ['math', 1, 1, 0.000821018062], ['missing', 3, 9, 0.007389162562], ['names', 2, 4, 0.00328407225], ['parent', 6, 36, 0.029556650246], ['path', 8, 64, 0.052545155993], ['print', 4, 16, 0.013136288998], ['range', 1, 1, 0.000821018062], ['read_text', 2, 4, 0.00328407225], ['resolve', 3, 9, 0.007389162562], ['s', 2, 4, 0.00328407225], ['self_test', 2, 4, 0.00328407225], ['sorted', 1, 1, 0.000821018062], ['stderr', 1, 1, 0.000821018062], ['suction', 4, 16, 0.013136288998], ['sys', 3, 9, 0.007389162562], ['text', 2, 4, 0.00328407225], ['v', 7, 49, 0.040229885057], ['walk', 4, 16, 0.013136288998], ['want', 6, 36, 0.029556650246], ['x', 4, 16, 0.013136288998]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, 1146, 0.940886699507, [0.032444368948, 0.013136288998, 0.007389162562, 0.210180623974]])
        self.assertEqual(self.share_bands, [['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'args', 'argv', 'check', 'contract', 'good', 'i', 'limits', 'parent', 'print', 'suction', 'v', 'walk', 'want', 'x'], ['append', 'key', 'path'], ['errors', 'get']])
        self.assertEqual(self.share_band_counts, [9, 15, 3, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.210180623974], ['errors', 15, 0.184729064039], ['append', 9, 0.066502463054], ['key', 8, 0.052545155993], ['path', 8, 0.052545155993], ['limits', 7, 0.040229885057], ['v', 7, 0.040229885057], ['contract', 6, 0.029556650246], ['parent', 6, 0.029556650246], ['want', 6, 0.029556650246]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 0.007389162562], ['cols', 3, 0.007389162562], ['freeze', 3, 0.007389162562], ['isinstance', 3, 0.007389162562], ['items', 3, 0.007389162562], ['json', 3, 0.007389162562], ['missing', 3, 0.007389162562], ['resolve', 3, 0.007389162562], ['sys', 3, 0.007389162562], ['Path', 4, 0.013136288998]])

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
