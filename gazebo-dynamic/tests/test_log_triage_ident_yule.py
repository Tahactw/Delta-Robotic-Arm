"""Identifier-yule parity for log_triage.py (Issue #5361, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, V_k distinct count with f_i==k,
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Indices [TTR,C,R,R_c,U,a2,S,K,1/K,repeat,hapax_type,hapax_token,dis]
per Issue formulas (12dp, 0.0 on invalid/zero denominator/log argument);
pairs [C-TTR,R-TTR,U-R,S-C,C/S,TTR/C,a2*U,K/10^4] from raw values.
Spectrum rows [k,V_k,V_k/n,k*V_k/N,k^2*V_k/sum_j(j^2*V_j)] by k asc.
Per identifier [id,f_i,c_i=f_i^2/sum_j(f_j^2)]; singleton/exactly-two/
eligible (f_i>=3) lists+counts; eligible c_i aggregate, bands
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,1.0], top/bottom-10 eligible.
Zero identifier-yule anchors in repo Markdown (code search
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
    def safe(fn):
        try:
            v = fn()
        except (ValueError, ZeroDivisionError, OverflowError):
            return 0.0
        return v if math.isfinite(v) else 0.0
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
    spectrum = collections.Counter(freq.values())
    V = {k: spectrum[k] for k in sorted(spectrum)}
    V1 = V.get(1, 0); V2 = V.get(2, 0)
    sumsq = sum(k * k * vk for k, vk in V.items())
    # Raw (unrounded) indices; pairwise values from raw, then rounded.
    TTR = safe(lambda: n / total)
    C = safe(lambda: math.log(n) / math.log(total)) if n > 0 and total > 1 else 0.0
    R = safe(lambda: n / math.sqrt(total))
    Rc = safe(lambda: n / math.sqrt(2 * total))
    U = safe(lambda: math.log(total) ** 2 / (math.log(total) - math.log(n))) if n > 0 and total > 1 else 0.0
    a2 = safe(lambda: (math.log(total) - math.log(n)) / math.log(total) ** 2) if n > 0 and total > 1 else 0.0
    S = safe(lambda: math.log(math.log(n)) / math.log(math.log(total))) if n > 1 and total > 1 else 0.0
    K = safe(lambda: 10 ** 4 * (sumsq - total) / (total * total))
    indices = [r(TTR), r(C), r(R), r(Rc), r(U), r(a2), r(S), r(K),
               r(1 / K) if K else 0.0,
               r((total - n) / total) if total else 0.0,
               r(V1 / n) if n else 0.0,
               r(V1 / total) if total else 0.0,
               r(V2 / n) if n else 0.0]
    pairs = [r(C - TTR), r(R - TTR), r(U - R), r(S - C),
             r(C / S) if S else 0.0, r(TTR / C) if C else 0.0,
             r(a2 * U), r(K / 10 ** 4)]
    spectrum_rows = [[k, vk, r(vk / n) if n else 0.0,
                      r(k * vk / total) if total else 0.0,
                      r(k * k * vk / sumsq) if sumsq else 0.0]
                     for k, vk in V.items()]
    per_id = [[x, freq[x], r(freq[x] * freq[x] / sumsq) if sumsq else 0.0]
              for x in sorted(freq)]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    cs = [p[2] for p in elig]
    bands = [sorted(p[0] for p in elig if p[2] < 0.001),
             sorted(p[0] for p in elig if 0.001 <= p[2] < 0.01),
             sorted(p[0] for p in elig if 0.01 <= p[2] < 0.05),
             sorted(p[0] for p in elig if 0.05 <= p[2] <= 1.0)]
    agg = [len(elig), agg4(cs)]
    top_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (p[2], p[0]))[:10]]
    if n == 0 or total == 0:
        return (indices, pairs, spectrum_rows, per_id, singletons, exactly_two,
                eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, bands, [len(x) for x in bands], top_elig, bot_elig,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (indices, pairs, spectrum_rows, per_id, singletons, exactly_two,
            eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, bands, [len(x) for x in bands], top_elig, bot_elig,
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


class TestLogTriageIdentYule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.indices, cls.pairs, cls.spectrum_rows, cls.per_id, cls.singletons,
         cls.exactly_two, cls.eligible_ids, cls.elig_counts, cls.agg, cls.bands,
         cls.band_counts, cls.top_elig, cls.bot_elig, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts, cls.top_shares) = _profile(cls.seq, cls.freq)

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

    def test_indices_pairs_spectrum(self):
        self.assertEqual(self.indices, [0.194731890875, 0.765222167754, 6.348976406564, 4.489404270674, 29.682744370126, 0.033689607252, 0.862170524928, 92.073322365481, 0.010860909266, 0.805268109125, 0.183574879227, 0.035747883349, 0.193236714976])
        self.assertEqual(self.pairs, [0.570490276879, 6.154244515689, 23.333767963562, 0.096948357175, 0.887553152919, 0.254477587139, 1.0, 0.009207332237])
        self.assertEqual(self.spectrum_rows, [[1, 38, 0.183574879227, 0.035747883349, 0.003313857155], [2, 40, 0.193236714976, 0.075258701787, 0.013953082759], [3, 27, 0.130434782609, 0.07619943556, 0.021191244441], [4, 23, 0.111111111111, 0.086547507056, 0.032092090346], [5, 17, 0.082125603865, 0.079962370649, 0.037062876079], [6, 8, 0.038647342995, 0.045155221072, 0.025115548967], [7, 18, 0.086956521739, 0.118532455315, 0.07691636871], [8, 5, 0.024154589372, 0.037629350894, 0.027906165518], [9, 7, 0.033816425121, 0.059266227658, 0.049446237028], [10, 3, 0.014492753623, 0.02822201317, 0.026162030174], [11, 1, 0.004830917874, 0.010348071496, 0.010552018837], [12, 3, 0.014492753623, 0.033866415804, 0.03767332345], [13, 2, 0.009661835749, 0.024459078081, 0.029475887329], [14, 5, 0.024154589372, 0.065851364064, 0.0854626319], [15, 1, 0.004830917874, 0.014111006585, 0.01962152263], [16, 1, 0.004830917874, 0.015051740357, 0.022324932415], [19, 1, 0.004830917874, 0.017873941675, 0.031481642975], [20, 1, 0.004830917874, 0.018814675447, 0.034882706898], [22, 1, 0.004830917874, 0.020696142992, 0.042208075347], [24, 1, 0.004830917874, 0.022577610536, 0.050231097933], [26, 1, 0.004830917874, 0.024459078081, 0.058951774658], [29, 1, 0.004830917874, 0.027281279398, 0.073340891253], [31, 1, 0.004830917874, 0.029162746943, 0.083805703323], [35, 1, 0.004830917874, 0.032925682032, 0.106828289875]])

    def test_per_id_eligible(self):
        self.assertEqual(self.per_id, [['ArgumentParser', 1, 8.7206767e-05], ['DEFAULT_BURST_ROWS', 3, 0.000784860905], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.000784860905], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.000784860905], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.000784860905], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.000784860905], ['DEFAULT_TORQUE_CAP', 3, 0.000784860905], ['DataError', 16, 0.022324932415], ['DictReader', 1, 8.7206767e-05], ['Error', 1, 8.7206767e-05], ['Exception', 1, 8.7206767e-05], ['FROZEN_COLUMNS', 2, 0.000348827069], ['JSONDecodeError', 1, 8.7206767e-05], ['OSError', 2, 0.000348827069], ['Optional', 9, 0.007063748147], ['Path', 9, 0.007063748147], ['REQUIRED_COLUMNS', 2, 0.000348827069], ['SeedTriage', 9, 0.007063748147], ['Sequence', 6, 0.003139443621], ['TORQUE_COLUMNS', 3, 0.000784860905], ['TemporaryDirectory', 1, 8.7206767e-05], ['Thresholds', 7, 0.004273131595], ['TypeError', 1, 8.7206767e-05], ['UnicodeDecodeError', 2, 0.000348827069], ['ValueError', 2, 0.000348827069], ['__doc__', 1, 8.7206767e-05], ['__file__', 1, 8.7206767e-05], ['__name__', 1, 8.7206767e-05], ['_parse_finite', 4, 0.001395308276], ['_runs', 3, 0.000784860905], ['_write_fixture', 5, 0.002180169181], ['a', 2, 0.000348827069], ['abs', 1, 8.7206767e-05], ['action', 2, 0.000348827069], ['add_argument', 10, 0.008720676725], ['all', 1, 8.7206767e-05], ['anomalies', 22, 0.042208075347], ['any', 2, 0.000348827069], ['append', 15, 0.01962152263], ['argparse', 1, 8.7206767e-05], ['args', 12, 0.012557774483], ['argv', 2, 0.000348827069], ['asdict', 1, 8.7206767e-05], ['b', 2, 0.000348827069], ['bad', 3, 0.000784860905], ['beside_script', 3, 0.000784860905], ['bool', 5, 0.002180169181], ['breach', 8, 0.005581233104], ['burst', 5, 0.002180169181], ['burst_rows', 7, 0.004273131595], ['c', 13, 0.014737943664], ['check', 14, 0.01709252638], ['checks', 6, 0.003139443621], ['cl', 2, 0.000348827069], ['classify', 2, 0.000348827069], ['clean', 3, 0.000784860905], ['closure', 14, 0.01709252638], ['closure_breach_episodes', 4, 0.001395308276], ['closure_breach_rows', 5, 0.002180169181], ['closure_fail_mm', 7, 0.004273131595], ['closure_max_mm', 3, 0.000784860905], ['closure_warn_mm', 7, 0.004273131595], ['closure_warn_rows', 4, 0.001395308276], ['column', 3, 0.000784860905], ['csv', 2, 0.000348827069], ['cubes', 7, 0.004273131595], ['current', 7, 0.004273131595], ['d', 7, 0.004273131595], ['dataclass', 2, 0.000348827069], ['default', 8, 0.005581233104], ['default_factory', 1, 8.7206767e-05], ['deltas', 4, 0.001395308276], ['description', 1, 8.7206767e-05], ['detail', 4, 0.001395308276], ['dict', 4, 0.001395308276], ['directory', 14, 0.01709252638], ['dumps', 2, 0.000348827069], ['encoding', 4, 0.001395308276], ['entry', 7, 0.004273131595], ['enumerate', 2, 0.000348827069], ['events', 3, 0.000784860905], ['exc', 3, 0.000784860905], ['exists', 2, 0.000348827069], ['exit', 1, 8.7206767e-05], ['failed', 3, 0.000784860905], ['field', 1, 8.7206767e-05], ['fieldnames', 4, 0.001395308276], ['file', 1, 8.7206767e-05], ['final', 3, 0.000784860905], ['final_outside_box', 4, 0.001395308276], ['flag', 2, 0.000348827069], ['flags', 2, 0.000348827069], ['float', 20, 0.034882706898], ['frozen', 8, 0.005581233104], ['frozen_rows', 3, 0.000784860905], ['gap_limit', 2, 0.000348827069], ['get', 10, 0.008720676725], ['handle', 2, 0.000348827069], ['help', 4, 0.001395308276], ['i', 13, 0.014737943664], ['indent', 1, 8.7206767e-05], ['index', 2, 0.000348827069], ['int', 29, 0.073340891253], ['is_dir', 1, 8.7206767e-05], ['isfinite', 2, 0.000348827069], ['isinstance', 5, 0.002180169181], ['isolated', 5, 0.002180169181], ['join', 6, 0.003139443621], ['json', 5, 0.002180169181], ['key', 4, 0.001395308276], ['kwargs', 2, 0.000348827069], ['len', 9, 0.007063748147], ['lengths', 4, 0.001395308276], ['lines', 8, 0.005581233104], ['list', 12, 0.012557774483], ['loads', 1, 8.7206767e-05], ['main', 7, 0.004273131595], ['map', 1, 8.7206767e-05], ['math', 2, 0.000348827069], ['max', 5, 0.002180169181], ['max_saturation_pct', 6, 0.003139443621], ['median', 1, 8.7206767e-05], ['missed', 7, 0.004273131595], ['missed_pick', 7, 0.004273131595], ['missing', 3, 0.000784860905], ['missing_events', 3, 0.000784860905], ['name', 6, 0.003139443621], ['nargs', 1, 8.7206767e-05], ['newline', 1, 8.7206767e-05], ['object', 1, 8.7206767e-05], ['ok', 5, 0.002180169181], ['open', 1, 8.7206767e-05], ['outcome', 9, 0.007063748147], ['parent', 2, 0.000348827069], ['parse_args', 1, 8.7206767e-05], ['parse_seeds', 2, 0.000348827069], ['parser', 12, 0.012557774483], ['part', 3, 0.000784860905], ['path', 19, 0.031481642975], ['payload', 3, 0.000784860905], ['pose', 5, 0.002180169181], ['positive', 3, 0.000784860905], ['previous', 4, 0.001395308276], ['print', 5, 0.002180169181], ['property', 1, 8.7206767e-05], ['r', 35, 0.106828289875], ['range', 5, 0.002180169181], ['raw', 7, 0.004273131595], ['read_text', 1, 8.7206767e-05], ['reader', 3, 0.000784860905], ['render_text', 2, 0.000348827069], ['resolve', 1, 8.7206767e-05], ['result', 11, 0.010552018837], ['results', 7, 0.004273131595], ['results_dir', 8, 0.005581233104], ['row', 7, 0.004273131595], ['row_number', 7, 0.004273131595], ['rows', 9, 0.007063748147], ['saturated', 4, 0.001395308276], ['saturated_rows', 5, 0.002180169181], ['saturation_bursts', 5, 0.002180169181], ['saturation_max_run', 5, 0.002180169181], ['saturation_pct', 4, 0.001395308276], ['saturation_runs', 4, 0.001395308276], ['seed', 14, 0.01709252638], ['seeds', 4, 0.001395308276], ['self', 14, 0.01709252638], ['self_test', 3, 0.000784860905], ['sorted_count', 2, 0.000348827069], ['split', 1, 8.7206767e-05], ['splitlines', 1, 8.7206767e-05], ['stale', 4, 0.001395308276], ['stale_frozen_rows', 5, 0.002180169181], ['stale_gap_factor', 6, 0.003139443621], ['stale_gaps', 5, 0.002180169181], ['stale_nonincreasing_t', 4, 0.001395308276], ['stale_rows', 4, 0.001395308276], ['statistics', 1, 8.7206767e-05], ['stderr', 1, 8.7206767e-05], ['str', 26, 0.058951774658], ['strip', 2, 0.000348827069], ['sum', 7, 0.004273131595], ['sys', 2, 0.000348827069], ['t', 2, 0.000348827069], ['tau', 2, 0.000348827069], ['taus', 7, 0.004273131595], ['tempfile', 1, 8.7206767e-05], ['thresholds', 24, 0.050231097933], ['times', 10, 0.008720676725], ['tmp', 2, 0.000348827069], ['torque_cap', 6, 0.003139443621], ['triage', 31, 0.083805703323], ['triage_control_log', 2, 0.000348827069], ['triage_result_json', 2, 0.000348827069], ['triage_seed', 3, 0.000784860905], ['tuple', 4, 0.001395308276], ['type', 6, 0.003139443621], ['unsorted', 3, 0.000784860905], ['v', 4, 0.001395308276], ['validate', 2, 0.000348827069], ['value', 7, 0.004273131595], ['values', 1, 8.7206767e-05], ['verdict', 2, 0.000348827069], ['verified', 9, 0.007063748147], ['warn_only', 4, 0.001395308276], ['write_text', 2, 0.000348827069], ['zip', 2, 0.000348827069]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.007618085737, 0.002180169181, 0.000784860905, 0.106828289875]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'TORQUE_COLUMNS', '_runs', 'bad', 'beside_script', 'clean', 'closure_max_mm', 'column', 'events', 'exc', 'failed', 'final', 'frozen_rows', 'missing', 'missing_events', 'part', 'payload', 'positive', 'reader', 'self_test', 'triage_seed', 'unsorted'], ['Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', '_parse_finite', '_write_fixture', 'add_argument', 'bool', 'breach', 'burst', 'burst_rows', 'checks', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_warn_mm', 'closure_warn_rows', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'encoding', 'entry', 'fieldnames', 'final_outside_box', 'frozen', 'get', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'ok', 'outcome', 'pose', 'previous', 'print', 'range', 'raw', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'tuple', 'type', 'v', 'value', 'verified', 'warn_only'], ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'list', 'parser', 'path', 'result', 'seed', 'self'], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [27, 81, 16, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.106828289875], ['triage', 31, 0.083805703323], ['int', 29, 0.073340891253], ['str', 26, 0.058951774658], ['thresholds', 24, 0.050231097933], ['anomalies', 22, 0.042208075347], ['float', 20, 0.034882706898], ['path', 19, 0.031481642975], ['DataError', 16, 0.022324932415], ['append', 15, 0.01962152263]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 0.000784860905], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.000784860905], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.000784860905], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.000784860905], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.000784860905], ['DEFAULT_TORQUE_CAP', 3, 0.000784860905], ['TORQUE_COLUMNS', 3, 0.000784860905], ['_runs', 3, 0.000784860905], ['bad', 3, 0.000784860905], ['beside_script', 3, 0.000784860905]])

    def test_no_md_anchors(self):
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-yule" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
