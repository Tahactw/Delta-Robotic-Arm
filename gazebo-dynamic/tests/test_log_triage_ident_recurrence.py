"""Identifier-recurrence parity for log_triage.py (Issue #5301, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "log_triage.py"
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


class TestLogTriageIdentRecurrence(unittest.TestCase):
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
        self.assertEqual(len(self.seq), 1063)
        self.assertEqual(len(self.freq), 207)
        self.assertEqual(max(self.freq.values()), 35)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 35), ['r'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_rankings(self):
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        bottom = sorted(self.freq.items(), key=lambda kv: (kv[1], kv[0]))
        self.assertEqual(ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})
        self.assertEqual(self.lists, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'], [], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [62, 0, 145])

    def test_recurrence_lines_lags(self):
        self.assertEqual(self.rec, [11467, 0.010148066009, 10404, 0.009216002041, 0.010148066009, 1.0])
        self.assertEqual(self.diag, [{2: 506, 3: 90, 4: 34, 5: 32, 6: 2, 7: 2, 8: 2}, 668, 1620, 0.155709342561, 2.425149700599, 8, 0.125, 0.829783510664])
        self.assertEqual(self.vert, [{2: 258, 3: 25}, 283, 591, 0.056805074971, 2.088339222615, 3])
        self.assertEqual(self.lags, [[1, 38, 0.035781544256], [2, 98, 0.092365692743], [3, 75, 0.070754716981], [4, 124, 0.117091595845], [5, 56, 0.052930056711], [6, 111, 0.105014191107], [7, 65, 0.061553030303], [8, 70, 0.0663507109], [9, 58, 0.055028462998], [10, 54, 0.051282051282], [11, 40, 0.038022813688], [12, 82, 0.078020932445], [13, 52, 0.049523809524], [14, 48, 0.045757864633], [15, 51, 0.048664122137], [16, 61, 0.058261700096], [17, 39, 0.037284894837], [18, 62, 0.059330143541], [19, 34, 0.032567049808], [20, 39, 0.037392138063]])
        self.assertEqual(self.lag_max, 4)
        self.assertEqual(self.lag_min, 19)

    def test_per_id_eligible(self):
        self.assertEqual(self.per_id, [['ArgumentParser', 1, 1, 8.7206767e-05], ['DEFAULT_BURST_ROWS', 3, 9, 0.000784860905], ['DEFAULT_CLOSURE_FAIL_MM', 3, 9, 0.000784860905], ['DEFAULT_CLOSURE_WARN_MM', 3, 9, 0.000784860905], ['DEFAULT_MAX_SATURATION_PCT', 3, 9, 0.000784860905], ['DEFAULT_STALE_GAP_FACTOR', 3, 9, 0.000784860905], ['DEFAULT_TORQUE_CAP', 3, 9, 0.000784860905], ['DataError', 16, 256, 0.022324932415], ['DictReader', 1, 1, 8.7206767e-05], ['Error', 1, 1, 8.7206767e-05], ['Exception', 1, 1, 8.7206767e-05], ['FROZEN_COLUMNS', 2, 4, 0.000348827069], ['JSONDecodeError', 1, 1, 8.7206767e-05], ['OSError', 2, 4, 0.000348827069], ['Optional', 9, 81, 0.007063748147], ['Path', 9, 81, 0.007063748147], ['REQUIRED_COLUMNS', 2, 4, 0.000348827069], ['SeedTriage', 9, 81, 0.007063748147], ['Sequence', 6, 36, 0.003139443621], ['TORQUE_COLUMNS', 3, 9, 0.000784860905], ['TemporaryDirectory', 1, 1, 8.7206767e-05], ['Thresholds', 7, 49, 0.004273131595], ['TypeError', 1, 1, 8.7206767e-05], ['UnicodeDecodeError', 2, 4, 0.000348827069], ['ValueError', 2, 4, 0.000348827069], ['__doc__', 1, 1, 8.7206767e-05], ['__file__', 1, 1, 8.7206767e-05], ['__name__', 1, 1, 8.7206767e-05], ['_parse_finite', 4, 16, 0.001395308276], ['_runs', 3, 9, 0.000784860905], ['_write_fixture', 5, 25, 0.002180169181], ['a', 2, 4, 0.000348827069], ['abs', 1, 1, 8.7206767e-05], ['action', 2, 4, 0.000348827069], ['add_argument', 10, 100, 0.008720676725], ['all', 1, 1, 8.7206767e-05], ['anomalies', 22, 484, 0.042208075347], ['any', 2, 4, 0.000348827069], ['append', 15, 225, 0.01962152263], ['argparse', 1, 1, 8.7206767e-05], ['args', 12, 144, 0.012557774483], ['argv', 2, 4, 0.000348827069], ['asdict', 1, 1, 8.7206767e-05], ['b', 2, 4, 0.000348827069], ['bad', 3, 9, 0.000784860905], ['beside_script', 3, 9, 0.000784860905], ['bool', 5, 25, 0.002180169181], ['breach', 8, 64, 0.005581233104], ['burst', 5, 25, 0.002180169181], ['burst_rows', 7, 49, 0.004273131595], ['c', 13, 169, 0.014737943664], ['check', 14, 196, 0.01709252638], ['checks', 6, 36, 0.003139443621], ['cl', 2, 4, 0.000348827069], ['classify', 2, 4, 0.000348827069], ['clean', 3, 9, 0.000784860905], ['closure', 14, 196, 0.01709252638], ['closure_breach_episodes', 4, 16, 0.001395308276], ['closure_breach_rows', 5, 25, 0.002180169181], ['closure_fail_mm', 7, 49, 0.004273131595], ['closure_max_mm', 3, 9, 0.000784860905], ['closure_warn_mm', 7, 49, 0.004273131595], ['closure_warn_rows', 4, 16, 0.001395308276], ['column', 3, 9, 0.000784860905], ['csv', 2, 4, 0.000348827069], ['cubes', 7, 49, 0.004273131595], ['current', 7, 49, 0.004273131595], ['d', 7, 49, 0.004273131595], ['dataclass', 2, 4, 0.000348827069], ['default', 8, 64, 0.005581233104], ['default_factory', 1, 1, 8.7206767e-05], ['deltas', 4, 16, 0.001395308276], ['description', 1, 1, 8.7206767e-05], ['detail', 4, 16, 0.001395308276], ['dict', 4, 16, 0.001395308276], ['directory', 14, 196, 0.01709252638], ['dumps', 2, 4, 0.000348827069], ['encoding', 4, 16, 0.001395308276], ['entry', 7, 49, 0.004273131595], ['enumerate', 2, 4, 0.000348827069], ['events', 3, 9, 0.000784860905], ['exc', 3, 9, 0.000784860905], ['exists', 2, 4, 0.000348827069], ['exit', 1, 1, 8.7206767e-05], ['failed', 3, 9, 0.000784860905], ['field', 1, 1, 8.7206767e-05], ['fieldnames', 4, 16, 0.001395308276], ['file', 1, 1, 8.7206767e-05], ['final', 3, 9, 0.000784860905], ['final_outside_box', 4, 16, 0.001395308276], ['flag', 2, 4, 0.000348827069], ['flags', 2, 4, 0.000348827069], ['float', 20, 400, 0.034882706898], ['frozen', 8, 64, 0.005581233104], ['frozen_rows', 3, 9, 0.000784860905], ['gap_limit', 2, 4, 0.000348827069], ['get', 10, 100, 0.008720676725], ['handle', 2, 4, 0.000348827069], ['help', 4, 16, 0.001395308276], ['i', 13, 169, 0.014737943664], ['indent', 1, 1, 8.7206767e-05], ['index', 2, 4, 0.000348827069], ['int', 29, 841, 0.073340891253], ['is_dir', 1, 1, 8.7206767e-05], ['isfinite', 2, 4, 0.000348827069], ['isinstance', 5, 25, 0.002180169181], ['isolated', 5, 25, 0.002180169181], ['join', 6, 36, 0.003139443621], ['json', 5, 25, 0.002180169181], ['key', 4, 16, 0.001395308276], ['kwargs', 2, 4, 0.000348827069], ['len', 9, 81, 0.007063748147], ['lengths', 4, 16, 0.001395308276], ['lines', 8, 64, 0.005581233104], ['list', 12, 144, 0.012557774483], ['loads', 1, 1, 8.7206767e-05], ['main', 7, 49, 0.004273131595], ['map', 1, 1, 8.7206767e-05], ['math', 2, 4, 0.000348827069], ['max', 5, 25, 0.002180169181], ['max_saturation_pct', 6, 36, 0.003139443621], ['median', 1, 1, 8.7206767e-05], ['missed', 7, 49, 0.004273131595], ['missed_pick', 7, 49, 0.004273131595], ['missing', 3, 9, 0.000784860905], ['missing_events', 3, 9, 0.000784860905], ['name', 6, 36, 0.003139443621], ['nargs', 1, 1, 8.7206767e-05], ['newline', 1, 1, 8.7206767e-05], ['object', 1, 1, 8.7206767e-05], ['ok', 5, 25, 0.002180169181], ['open', 1, 1, 8.7206767e-05], ['outcome', 9, 81, 0.007063748147], ['parent', 2, 4, 0.000348827069], ['parse_args', 1, 1, 8.7206767e-05], ['parse_seeds', 2, 4, 0.000348827069], ['parser', 12, 144, 0.012557774483], ['part', 3, 9, 0.000784860905], ['path', 19, 361, 0.031481642975], ['payload', 3, 9, 0.000784860905], ['pose', 5, 25, 0.002180169181], ['positive', 3, 9, 0.000784860905], ['previous', 4, 16, 0.001395308276], ['print', 5, 25, 0.002180169181], ['property', 1, 1, 8.7206767e-05], ['r', 35, 1225, 0.106828289875], ['range', 5, 25, 0.002180169181], ['raw', 7, 49, 0.004273131595], ['read_text', 1, 1, 8.7206767e-05], ['reader', 3, 9, 0.000784860905], ['render_text', 2, 4, 0.000348827069], ['resolve', 1, 1, 8.7206767e-05], ['result', 11, 121, 0.010552018837], ['results', 7, 49, 0.004273131595], ['results_dir', 8, 64, 0.005581233104], ['row', 7, 49, 0.004273131595], ['row_number', 7, 49, 0.004273131595], ['rows', 9, 81, 0.007063748147], ['saturated', 4, 16, 0.001395308276], ['saturated_rows', 5, 25, 0.002180169181], ['saturation_bursts', 5, 25, 0.002180169181], ['saturation_max_run', 5, 25, 0.002180169181], ['saturation_pct', 4, 16, 0.001395308276], ['saturation_runs', 4, 16, 0.001395308276], ['seed', 14, 196, 0.01709252638], ['seeds', 4, 16, 0.001395308276], ['self', 14, 196, 0.01709252638], ['self_test', 3, 9, 0.000784860905], ['sorted_count', 2, 4, 0.000348827069], ['split', 1, 1, 8.7206767e-05], ['splitlines', 1, 1, 8.7206767e-05], ['stale', 4, 16, 0.001395308276], ['stale_frozen_rows', 5, 25, 0.002180169181], ['stale_gap_factor', 6, 36, 0.003139443621], ['stale_gaps', 5, 25, 0.002180169181], ['stale_nonincreasing_t', 4, 16, 0.001395308276], ['stale_rows', 4, 16, 0.001395308276], ['statistics', 1, 1, 8.7206767e-05], ['stderr', 1, 1, 8.7206767e-05], ['str', 26, 676, 0.058951774658], ['strip', 2, 4, 0.000348827069], ['sum', 7, 49, 0.004273131595], ['sys', 2, 4, 0.000348827069], ['t', 2, 4, 0.000348827069], ['tau', 2, 4, 0.000348827069], ['taus', 7, 49, 0.004273131595], ['tempfile', 1, 1, 8.7206767e-05], ['thresholds', 24, 576, 0.050231097933], ['times', 10, 100, 0.008720676725], ['tmp', 2, 4, 0.000348827069], ['torque_cap', 6, 36, 0.003139443621], ['triage', 31, 961, 0.083805703323], ['triage_control_log', 2, 4, 0.000348827069], ['triage_result_json', 2, 4, 0.000348827069], ['triage_seed', 3, 9, 0.000784860905], ['tuple', 4, 16, 0.001395308276], ['type', 6, 36, 0.003139443621], ['unsorted', 3, 9, 0.000784860905], ['v', 4, 16, 0.001395308276], ['validate', 2, 4, 0.000348827069], ['value', 7, 49, 0.004273131595], ['values', 1, 1, 8.7206767e-05], ['verdict', 2, 4, 0.000348827069], ['verified', 9, 81, 0.007063748147], ['warn_only', 4, 16, 0.001395308276], ['write_text', 2, 4, 0.000348827069], ['zip', 2, 4, 0.000348827069]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, 11269, 0.982733060085, [0.007618085737, 0.002180169181, 0.000784860905, 0.106828289875]])
        self.assertEqual(self.share_bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'checks', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'list', 'parser', 'path', 'result', 'seed', 'self'], ['int', 'str', 'thresholds', 'triage'], ['r']])
        self.assertEqual(self.share_band_counts, [108, 16, 4, 1])
        self.assertEqual(self.top_elig, [['r', 35, 0.106828289875], ['triage', 31, 0.083805703323], ['int', 29, 0.073340891253], ['str', 26, 0.058951774658], ['thresholds', 24, 0.050231097933], ['anomalies', 22, 0.042208075347], ['float', 20, 0.034882706898], ['path', 19, 0.031481642975], ['DataError', 16, 0.022324932415], ['append', 15, 0.01962152263]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 0.000784860905], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.000784860905], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.000784860905], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.000784860905], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.000784860905], ['DEFAULT_TORQUE_CAP', 3, 0.000784860905], ['TORQUE_COLUMNS', 3, 0.000784860905], ['_runs', 3, 0.000784860905], ['bad', 3, 0.000784860905], ['beside_script', 3, 0.000784860905]])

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
