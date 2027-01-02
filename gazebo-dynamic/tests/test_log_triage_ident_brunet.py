"""Identifier-brunet parity for log_triage.py (Issue #5421, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp.
Brunet W_a=N**(V**(-a)) for a in (0.165,0.17,0.20) (0.0 if N==0 or
V==0): pin a,W_a,ln,log10,1/W_a; pairs diffs W.165-W.17,W.17-W.20,
W.165-W.20 and ratios W.17/W.165,W.20/W.17,W.20/W.165.
Honore R_ln=100*ln(N)/(1-V1/V), R_log10=100*log10(N)/(1-V1/V)
(0.0 if N<=1 or V==0 or V1==V): pin V1,V2,V1/V,V2/V,(V-V1)/V,
R_ln,R_log10,ratio; sensitivity R_ln at V1-1 floored 0 / V1+1
capped V and each minus R_ln.
Spectrum k=1..10 and f_i>10: V_k, type share V_k/V, token share;
shares hapax V1/N, dis 2*V2/N, repeat type (V-V1)/V, repeat token
(N-V1)/N.
Leave-one-occurrence-out eligible f_i>=3: N'=N-1,V'=V,V1'=V1,
per-id [id,f_i,delta_W,delta_R] with delta_W=W_0.165(N',V')-
W_0.165(N,V), delta_R=R_ln(N',V',V1')-R_ln(N,V,V1); aggregate
count + mean/median/min/max of delta_W and delta_R over rounded
per-id values; delta_W bands (-inf,-0.01),[-0.01,-0.001),
[-0.001,0),[0,inf); top/bottom-10 eligible by delta_W.
Zero identifier-brunet anchors in repo Markdown (code search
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
    def brunet(N, V, a):
        if N == 0 or V == 0: return 0.0
        return N ** (V ** (-a))
    def honore(N, V, V1, logf):
        if N <= 1 or V == 0 or V1 == V: return 0.0
        return 100 * logf(N) / (1 - V1 / V)
    V1 = sum(1 for f in freq.values() if f == 1)
    V2 = sum(1 for f in freq.values() if f == 2)
    brunet_rows = []
    ws = []
    for a in (0.165, 0.17, 0.20):
        w = brunet(total, n, a); ws.append(w)
        brunet_rows.append([a, r(w), r(math.log(w)) if w > 0 else 0.0,
                            r(math.log10(w)) if w > 0 else 0.0,
                            r(1 / w) if w else 0.0])
    brunet_pairs = [r(ws[0] - ws[1]), r(ws[1] - ws[2]), r(ws[0] - ws[2]),
                    r(ws[1] / ws[0]) if ws[0] else 0.0,
                    r(ws[2] / ws[1]) if ws[1] else 0.0,
                    r(ws[2] / ws[0]) if ws[0] else 0.0]
    r_ln = honore(total, n, V1, math.log)
    r_log10 = honore(total, n, V1, math.log10)
    honore_row = [V1, V2,
                  r(V1 / n) if n else 0.0, r(V2 / n) if n else 0.0,
                  r((n - V1) / n) if n else 0.0,
                  r(r_ln), r(r_log10),
                  r(r_ln / r_log10) if r_log10 else 0.0]
    r_minus = honore(total, n, max(V1 - 1, 0), math.log)
    r_plus = honore(total, n, min(V1 + 1, n), math.log)
    sensitivity = [r(r_minus), r(r_minus - r_ln), r(r_plus), r(r_plus - r_ln)]
    spectrum = []
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        spectrum.append([k, vk, r(vk / n) if n else 0.0,
                         r(k * vk / total) if total else 0.0])
    vk_gt = sum(1 for f in freq.values() if f > 10)
    tok_gt = sum(f for f in freq.values() if f > 10)
    spectrum.append([">10", vk_gt, r(vk_gt / n) if n else 0.0,
                     r(tok_gt / total) if total else 0.0])
    shares = [r(V1 / total) if total else 0.0,
              r(2 * V2 / total) if total else 0.0,
              r((n - V1) / n) if n else 0.0,
              r((total - V1) / total) if total else 0.0]
    # Leave-one-occurrence-out, eligible f_i>=3.
    d_w = brunet(total - 1, n, 0.165) - ws[0] if total >= 1 else 0.0
    d_r = honore(total - 1, n, V1, math.log) - r_ln if total >= 1 else 0.0
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    per_id = [[x, freq[x], r(d_w), r(d_r)] for x in eligible_ids]
    dws = [p[2] for p in per_id]; drs = [p[3] for p in per_id]
    bands = [sorted(p[0] for p in per_id if p[2] < -0.01),
             sorted(p[0] for p in per_id if -0.01 <= p[2] < -0.001),
             sorted(p[0] for p in per_id if -0.001 <= p[2] < 0),
             sorted(p[0] for p in per_id if p[2] >= 0)]
    agg = [len(per_id), agg4(dws), agg4(drs)]
    top_elig = [[p[0], p[1], p[2], p[3]] for p in sorted(per_id, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2], p[3]] for p in sorted(per_id, key=lambda p: (p[2], p[0]))[:10]]
    ttr = r(n / total) if total else 0.0
    if n == 0 or total == 0:
        return (brunet_rows, brunet_pairs, honore_row, sensitivity,
                spectrum, shares, per_id, singletons, exactly_two,
                eligible_ids,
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
    return (brunet_rows, brunet_pairs, honore_row, sensitivity,
            spectrum, shares, per_id, singletons, exactly_two,
            eligible_ids,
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


class TestLogTriageIdentBrunet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.brunet_rows, cls.brunet_pairs, cls.honore_row,
         cls.sensitivity, cls.spectrum, cls.shares, cls.per_id,
         cls.singletons, cls.exactly_two, cls.eligible_ids,
         cls.elig_counts, cls.agg, cls.bands, cls.band_counts,
         cls.top_elig, cls.bot_elig, cls.ttr, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 1063)
        self.assertEqual(len(self.freq), 207)
        self.assertEqual(max(self.freq.values()), 35)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 35), ['r'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.ttr, 0.194731890875)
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

    def test_brunet(self):
        self.assertEqual(self.brunet_rows, [[0.165, 18.008667433475, 2.890853166083, 1.255481578022, 0.055528817093], [0.17, 16.689690280032, 2.814791180284, 1.222448277307, 0.059917229333], [0.2, 11.008316615902, 2.398651043123, 1.04172091204, 0.090840410473]])
        self.assertEqual(self.brunet_pairs, [1.318977153443, 5.68137366413, 7.000350817573, 0.926758758897, 0.659587831242, 0.611278799865])

    def test_honore_spectrum(self):
        self.assertEqual(self.honore_row, [38, 40, 0.183574879227, 0.193236714976, 0.816425120773, 853.58108184425, 370.705553701966, 2.302585092994])
        self.assertEqual(self.sensitivity, [848.560016656931, -5.021065187319, 858.661921617133, 5.080839772882])
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787], [3, 27, 0.130434782609, 0.07619943556], [4, 23, 0.111111111111, 0.086547507056], [5, 17, 0.082125603865, 0.079962370649], [6, 8, 0.038647342995, 0.045155221072], [7, 18, 0.086956521739, 0.118532455315], [8, 5, 0.024154589372, 0.037629350894], [9, 7, 0.033816425121, 0.059266227658], [10, 3, 0.014492753623, 0.02822201317], ['>10', 21, 0.101449275362, 0.35747883349]])
        self.assertEqual(self.shares, [0.035747883349, 0.075258701787, 0.816425120773, 0.964252116651])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, -0.007029635194, -0.115280203428], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.007029635194, -0.115280203428], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.007029635194, -0.115280203428], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.007029635194, -0.115280203428], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.007029635194, -0.115280203428], ['DEFAULT_TORQUE_CAP', 3, -0.007029635194, -0.115280203428], ['DataError', 16, -0.007029635194, -0.115280203428], ['Optional', 9, -0.007029635194, -0.115280203428], ['Path', 9, -0.007029635194, -0.115280203428], ['SeedTriage', 9, -0.007029635194, -0.115280203428], ['Sequence', 6, -0.007029635194, -0.115280203428], ['TORQUE_COLUMNS', 3, -0.007029635194, -0.115280203428], ['Thresholds', 7, -0.007029635194, -0.115280203428], ['_parse_finite', 4, -0.007029635194, -0.115280203428], ['_runs', 3, -0.007029635194, -0.115280203428], ['_write_fixture', 5, -0.007029635194, -0.115280203428], ['add_argument', 10, -0.007029635194, -0.115280203428], ['anomalies', 22, -0.007029635194, -0.115280203428], ['append', 15, -0.007029635194, -0.115280203428], ['args', 12, -0.007029635194, -0.115280203428], ['bad', 3, -0.007029635194, -0.115280203428], ['beside_script', 3, -0.007029635194, -0.115280203428], ['bool', 5, -0.007029635194, -0.115280203428], ['breach', 8, -0.007029635194, -0.115280203428], ['burst', 5, -0.007029635194, -0.115280203428], ['burst_rows', 7, -0.007029635194, -0.115280203428], ['c', 13, -0.007029635194, -0.115280203428], ['check', 14, -0.007029635194, -0.115280203428], ['checks', 6, -0.007029635194, -0.115280203428], ['clean', 3, -0.007029635194, -0.115280203428], ['closure', 14, -0.007029635194, -0.115280203428], ['closure_breach_episodes', 4, -0.007029635194, -0.115280203428], ['closure_breach_rows', 5, -0.007029635194, -0.115280203428], ['closure_fail_mm', 7, -0.007029635194, -0.115280203428], ['closure_max_mm', 3, -0.007029635194, -0.115280203428], ['closure_warn_mm', 7, -0.007029635194, -0.115280203428], ['closure_warn_rows', 4, -0.007029635194, -0.115280203428], ['column', 3, -0.007029635194, -0.115280203428], ['cubes', 7, -0.007029635194, -0.115280203428], ['current', 7, -0.007029635194, -0.115280203428], ['d', 7, -0.007029635194, -0.115280203428], ['default', 8, -0.007029635194, -0.115280203428], ['deltas', 4, -0.007029635194, -0.115280203428], ['detail', 4, -0.007029635194, -0.115280203428], ['dict', 4, -0.007029635194, -0.115280203428], ['directory', 14, -0.007029635194, -0.115280203428], ['encoding', 4, -0.007029635194, -0.115280203428], ['entry', 7, -0.007029635194, -0.115280203428], ['events', 3, -0.007029635194, -0.115280203428], ['exc', 3, -0.007029635194, -0.115280203428], ['failed', 3, -0.007029635194, -0.115280203428], ['fieldnames', 4, -0.007029635194, -0.115280203428], ['final', 3, -0.007029635194, -0.115280203428], ['final_outside_box', 4, -0.007029635194, -0.115280203428], ['float', 20, -0.007029635194, -0.115280203428], ['frozen', 8, -0.007029635194, -0.115280203428], ['frozen_rows', 3, -0.007029635194, -0.115280203428], ['get', 10, -0.007029635194, -0.115280203428], ['help', 4, -0.007029635194, -0.115280203428], ['i', 13, -0.007029635194, -0.115280203428], ['int', 29, -0.007029635194, -0.115280203428], ['isinstance', 5, -0.007029635194, -0.115280203428], ['isolated', 5, -0.007029635194, -0.115280203428], ['join', 6, -0.007029635194, -0.115280203428], ['json', 5, -0.007029635194, -0.115280203428], ['key', 4, -0.007029635194, -0.115280203428], ['len', 9, -0.007029635194, -0.115280203428], ['lengths', 4, -0.007029635194, -0.115280203428], ['lines', 8, -0.007029635194, -0.115280203428], ['list', 12, -0.007029635194, -0.115280203428], ['main', 7, -0.007029635194, -0.115280203428], ['max', 5, -0.007029635194, -0.115280203428], ['max_saturation_pct', 6, -0.007029635194, -0.115280203428], ['missed', 7, -0.007029635194, -0.115280203428], ['missed_pick', 7, -0.007029635194, -0.115280203428], ['missing', 3, -0.007029635194, -0.115280203428], ['missing_events', 3, -0.007029635194, -0.115280203428], ['name', 6, -0.007029635194, -0.115280203428], ['ok', 5, -0.007029635194, -0.115280203428], ['outcome', 9, -0.007029635194, -0.115280203428], ['parser', 12, -0.007029635194, -0.115280203428], ['part', 3, -0.007029635194, -0.115280203428], ['path', 19, -0.007029635194, -0.115280203428], ['payload', 3, -0.007029635194, -0.115280203428], ['pose', 5, -0.007029635194, -0.115280203428], ['positive', 3, -0.007029635194, -0.115280203428], ['previous', 4, -0.007029635194, -0.115280203428], ['print', 5, -0.007029635194, -0.115280203428], ['r', 35, -0.007029635194, -0.115280203428], ['range', 5, -0.007029635194, -0.115280203428], ['raw', 7, -0.007029635194, -0.115280203428], ['reader', 3, -0.007029635194, -0.115280203428], ['result', 11, -0.007029635194, -0.115280203428], ['results', 7, -0.007029635194, -0.115280203428], ['results_dir', 8, -0.007029635194, -0.115280203428], ['row', 7, -0.007029635194, -0.115280203428], ['row_number', 7, -0.007029635194, -0.115280203428], ['rows', 9, -0.007029635194, -0.115280203428], ['saturated', 4, -0.007029635194, -0.115280203428], ['saturated_rows', 5, -0.007029635194, -0.115280203428], ['saturation_bursts', 5, -0.007029635194, -0.115280203428], ['saturation_max_run', 5, -0.007029635194, -0.115280203428], ['saturation_pct', 4, -0.007029635194, -0.115280203428], ['saturation_runs', 4, -0.007029635194, -0.115280203428], ['seed', 14, -0.007029635194, -0.115280203428], ['seeds', 4, -0.007029635194, -0.115280203428], ['self', 14, -0.007029635194, -0.115280203428], ['self_test', 3, -0.007029635194, -0.115280203428], ['stale', 4, -0.007029635194, -0.115280203428], ['stale_frozen_rows', 5, -0.007029635194, -0.115280203428], ['stale_gap_factor', 6, -0.007029635194, -0.115280203428], ['stale_gaps', 5, -0.007029635194, -0.115280203428], ['stale_nonincreasing_t', 4, -0.007029635194, -0.115280203428], ['stale_rows', 4, -0.007029635194, -0.115280203428], ['str', 26, -0.007029635194, -0.115280203428], ['sum', 7, -0.007029635194, -0.115280203428], ['taus', 7, -0.007029635194, -0.115280203428], ['thresholds', 24, -0.007029635194, -0.115280203428], ['times', 10, -0.007029635194, -0.115280203428], ['torque_cap', 6, -0.007029635194, -0.115280203428], ['triage', 31, -0.007029635194, -0.115280203428], ['triage_seed', 3, -0.007029635194, -0.115280203428], ['tuple', 4, -0.007029635194, -0.115280203428], ['type', 6, -0.007029635194, -0.115280203428], ['unsorted', 3, -0.007029635194, -0.115280203428], ['v', 4, -0.007029635194, -0.115280203428], ['value', 7, -0.007029635194, -0.115280203428], ['verified', 9, -0.007029635194, -0.115280203428], ['warn_only', 4, -0.007029635194, -0.115280203428]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.007029635194, -0.007029635194, -0.007029635194, -0.007029635194], [-0.115280203428, -0.115280203428, -0.115280203428, -0.115280203428]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], []])
        self.assertEqual(self.band_counts, [0, 129, 0, 0])
        self.assertEqual(self.top_elig, [['DEFAULT_BURST_ROWS', 3, -0.007029635194, -0.115280203428], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.007029635194, -0.115280203428], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.007029635194, -0.115280203428], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.007029635194, -0.115280203428], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.007029635194, -0.115280203428], ['DEFAULT_TORQUE_CAP', 3, -0.007029635194, -0.115280203428], ['DataError', 16, -0.007029635194, -0.115280203428], ['Optional', 9, -0.007029635194, -0.115280203428], ['Path', 9, -0.007029635194, -0.115280203428], ['SeedTriage', 9, -0.007029635194, -0.115280203428]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.007029635194, -0.115280203428], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.007029635194, -0.115280203428], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.007029635194, -0.115280203428], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.007029635194, -0.115280203428], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.007029635194, -0.115280203428], ['DEFAULT_TORQUE_CAP', 3, -0.007029635194, -0.115280203428], ['DataError', 16, -0.007029635194, -0.115280203428], ['Optional', 9, -0.007029635194, -0.115280203428], ['Path', 9, -0.007029635194, -0.115280203428], ['SeedTriage', 9, -0.007029635194, -0.115280203428]])
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-brunet" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
