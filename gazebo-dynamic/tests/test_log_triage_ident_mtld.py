"""Identifier-mtld parity for log_triage.py (Issue #5391, static, no sim).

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


class TestLogTriageIdentMtld(unittest.TestCase):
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

    def test_mtld(self):
        self.assertEqual(self.mtld_rows, [[85, [30, 13, 6, 17, 3, 30, 3, 13, 5, 23, 24, 5, 31, 9, 7, 9, 16, 7, 37, 19, 6, 25, 21, 6, 25, 17, 14, 14, 9, 16, 19, 12, 2, 3, 14, 6, 20, 12, 6, 13, 13, 6, 6, 6, 7, 9, 17, 13, 2, 23, 20, 3, 27, 17, 7, 13, 10, 10, 14, 14, 9, 13, 6, 7, 7, 6, 3, 19, 7, 19, 25, 9, 10, 12, 10, 10, 3, 12, 7, 3, 3, 3, 3, 30, 19], 12.458823529412, 2, 37, 4, 4, 1.0, 0.0, 85.0, 12.505882352941], [91, [24, 6, 28, 3, 3, 3, 3, 13, 5, 13, 12, 9, 10, 10, 7, 27, 10, 7, 7, 13, 6, 9, 10, 3, 3, 10, 20, 3, 16, 13, 13, 5, 16, 17, 35, 9, 5, 16, 7, 9, 27, 3, 6, 6, 6, 13, 7, 10, 7, 3, 6, 21, 7, 14, 12, 31, 3, 3, 13, 10, 13, 19, 10, 14, 3, 21, 13, 35, 7, 9, 7, 32, 14, 3, 13, 21, 13, 5, 3, 6, 17, 24, 3, 6, 7, 24, 25, 6, 10, 9, 6], 11.472527472527, 3, 35, 19, 17, 0.894736842105, 0.375939849624, 91.375939849624, 11.633259277545]])
        self.assertEqual(self.mtld_summary, [12.069570815243, 0.872623075397, 0.930222990208])

    def test_mattr(self):
        self.assertEqual(self.mattr_rows, [[10, 1054, 0.759962049336, 0.3, 1.0, 0.8], [25, 1039, 0.603310875842, 0.28, 0.88, 0.6], [50, 1014, 0.511854043393, 0.28, 0.7, 0.52], [100, 964, 0.436203319502, 0.29, 0.55, 0.44]])
        self.assertEqual(self.mattr_pairs, [0.323758729834, 0.573980397947])

    def test_hdd_eligible_anchors(self):
        self.assertEqual(self.hdd, [42, 35.469008157678, 0.84450019423])
        self.assertEqual(self.per_id, [['ArgumentParser', 1, 0.039510818438], ['DEFAULT_BURST_ROWS', 3, 0.114013850477], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.114013850477], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.114013850477], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.114013850477], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.114013850477], ['DEFAULT_TORQUE_CAP', 3, 0.114013850477], ['DataError', 16, 0.47779305947], ['DictReader', 1, 0.039510818438], ['Error', 1, 0.039510818438], ['Exception', 1, 0.039510818438], ['FROZEN_COLUMNS', 2, 0.077496266297], ['JSONDecodeError', 1, 0.039510818438], ['OSError', 2, 0.077496266297], ['Optional', 9, 0.305257357872], ['Path', 9, 0.305257357872], ['REQUIRED_COLUMNS', 2, 0.077496266297], ['SeedTriage', 9, 0.305257357872], ['Sequence', 6, 0.215303205549], ['TORQUE_COLUMNS', 3, 0.114013850477], ['TemporaryDirectory', 1, 0.039510818438], ['Thresholds', 7, 0.246483210627], ['TypeError', 1, 0.039510818438], ['UnicodeDecodeError', 2, 0.077496266297], ['ValueError', 2, 0.077496266297], ['__doc__', 1, 0.039510818438], ['__file__', 1, 0.039510818438], ['__name__', 1, 0.039510818438], ['_parse_finite', 4, 0.149118962062], ['_runs', 3, 0.114013850477], ['_write_fixture', 5, 0.182864952235], ['a', 2, 0.077496266297], ['abs', 1, 0.039510818438], ['action', 2, 0.077496266297], ['add_argument', 10, 0.332941599778], ['all', 1, 0.039510818438], ['anomalies', 22, 0.591776536096], ['any', 2, 0.077496266297], ['append', 15, 0.455991179249], ['argparse', 1, 0.039510818438], ['args', 12, 0.385117297446], ['argv', 2, 0.077496266297], ['asdict', 1, 0.039510818438], ['b', 2, 0.077496266297], ['bad', 3, 0.114013850477], ['beside_script', 3, 0.114013850477], ['bool', 5, 0.182864952235], ['breach', 8, 0.276452628386], ['burst', 5, 0.182864952235], ['burst_rows', 7, 0.246483210627], ['c', 13, 0.409689203733], ['check', 14, 0.433301635583], ['checks', 6, 0.215303205549], ['cl', 2, 0.077496266297], ['classify', 2, 0.077496266297], ['clean', 3, 0.114013850477], ['closure', 14, 0.433301635583], ['closure_breach_episodes', 4, 0.149118962062], ['closure_breach_rows', 5, 0.182864952235], ['closure_fail_mm', 7, 0.246483210627], ['closure_max_mm', 3, 0.114013850477], ['closure_warn_mm', 7, 0.246483210627], ['closure_warn_rows', 4, 0.149118962062], ['column', 3, 0.114013850477], ['csv', 2, 0.077496266297], ['cubes', 7, 0.246483210627], ['current', 7, 0.246483210627], ['d', 7, 0.246483210627], ['dataclass', 2, 0.077496266297], ['default', 8, 0.276452628386], ['default_factory', 1, 0.039510818438], ['deltas', 4, 0.149118962062], ['description', 1, 0.039510818438], ['detail', 4, 0.149118962062], ['dict', 4, 0.149118962062], ['directory', 14, 0.433301635583], ['dumps', 2, 0.077496266297], ['encoding', 4, 0.149118962062], ['entry', 7, 0.246483210627], ['enumerate', 2, 0.077496266297], ['events', 3, 0.114013850477], ['exc', 3, 0.114013850477], ['exists', 2, 0.077496266297], ['exit', 1, 0.039510818438], ['failed', 3, 0.114013850477], ['field', 1, 0.039510818438], ['fieldnames', 4, 0.149118962062], ['file', 1, 0.039510818438], ['final', 3, 0.114013850477], ['final_outside_box', 4, 0.149118962062], ['flag', 2, 0.077496266297], ['flags', 2, 0.077496266297], ['float', 20, 0.556783506581], ['frozen', 8, 0.276452628386], ['frozen_rows', 3, 0.114013850477], ['gap_limit', 2, 0.077496266297], ['get', 10, 0.332941599778], ['handle', 2, 0.077496266297], ['help', 4, 0.149118962062], ['i', 13, 0.409689203733], ['indent', 1, 0.039510818438], ['index', 2, 0.077496266297], ['int', 29, 0.694274705561], ['is_dir', 1, 0.039510818438], ['isfinite', 2, 0.077496266297], ['isinstance', 5, 0.182864952235], ['isolated', 5, 0.182864952235], ['join', 6, 0.215303205549], ['json', 5, 0.182864952235], ['key', 4, 0.149118962062], ['kwargs', 2, 0.077496266297], ['len', 9, 0.305257357872], ['lengths', 4, 0.149118962062], ['lines', 8, 0.276452628386], ['list', 12, 0.385117297446], ['loads', 1, 0.039510818438], ['main', 7, 0.246483210627], ['map', 1, 0.039510818438], ['math', 2, 0.077496266297], ['max', 5, 0.182864952235], ['max_saturation_pct', 6, 0.215303205549], ['median', 1, 0.039510818438], ['missed', 7, 0.246483210627], ['missed_pick', 7, 0.246483210627], ['missing', 3, 0.114013850477], ['missing_events', 3, 0.114013850477], ['name', 6, 0.215303205549], ['nargs', 1, 0.039510818438], ['newline', 1, 0.039510818438], ['object', 1, 0.039510818438], ['ok', 5, 0.182864952235], ['open', 1, 0.039510818438], ['outcome', 9, 0.305257357872], ['parent', 2, 0.077496266297], ['parse_args', 1, 0.039510818438], ['parse_seeds', 2, 0.077496266297], ['parser', 12, 0.385117297446], ['part', 3, 0.114013850477], ['path', 19, 0.538205569731], ['payload', 3, 0.114013850477], ['pose', 5, 0.182864952235], ['positive', 3, 0.114013850477], ['previous', 4, 0.149118962062], ['print', 5, 0.182864952235], ['property', 1, 0.039510818438], ['r', 35, 0.761762315332], ['range', 5, 0.182864952235], ['raw', 7, 0.246483210627], ['read_text', 1, 0.039510818438], ['reader', 3, 0.114013850477], ['render_text', 2, 0.077496266297], ['resolve', 1, 0.039510818438], ['result', 11, 0.359547917736], ['results', 7, 0.246483210627], ['results_dir', 8, 0.276452628386], ['row', 7, 0.246483210627], ['row_number', 7, 0.246483210627], ['rows', 9, 0.305257357872], ['saturated', 4, 0.149118962062], ['saturated_rows', 5, 0.182864952235], ['saturation_bursts', 5, 0.182864952235], ['saturation_max_run', 5, 0.182864952235], ['saturation_pct', 4, 0.149118962062], ['saturation_runs', 4, 0.149118962062], ['seed', 14, 0.433301635583], ['seeds', 4, 0.149118962062], ['self', 14, 0.433301635583], ['self_test', 3, 0.114013850477], ['sorted_count', 2, 0.077496266297], ['split', 1, 0.039510818438], ['splitlines', 1, 0.039510818438], ['stale', 4, 0.149118962062], ['stale_frozen_rows', 5, 0.182864952235], ['stale_gap_factor', 6, 0.215303205549], ['stale_gaps', 5, 0.182864952235], ['stale_nonincreasing_t', 4, 0.149118962062], ['stale_rows', 4, 0.149118962062], ['statistics', 1, 0.039510818438], ['stderr', 1, 0.039510818438], ['str', 26, 0.653860214762], ['strip', 2, 0.077496266297], ['sum', 7, 0.246483210627], ['sys', 2, 0.077496266297], ['t', 2, 0.077496266297], ['tau', 2, 0.077496266297], ['taus', 7, 0.246483210627], ['tempfile', 1, 0.039510818438], ['thresholds', 24, 0.624067455516], ['times', 10, 0.332941599778], ['tmp', 2, 0.077496266297], ['torque_cap', 6, 0.215303205549], ['triage', 31, 0.718618307034], ['triage_control_log', 2, 0.077496266297], ['triage_result_json', 2, 0.077496266297], ['triage_seed', 3, 0.114013850477], ['tuple', 4, 0.149118962062], ['type', 6, 0.215303205549], ['unsorted', 3, 0.114013850477], ['v', 4, 0.149118962062], ['validate', 2, 0.077496266297], ['value', 7, 0.246483210627], ['values', 1, 0.039510818438], ['verdict', 2, 0.077496266297], ['verified', 9, 0.305257357872], ['warn_only', 4, 0.149118962062], ['write_text', 2, 0.077496266297], ['zip', 2, 0.077496266297]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.239284855854, 0.182864952235, 0.114013850477, 0.761762315332]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'bad', 'beside_script', 'bool', 'burst', 'burst_rows', 'checks', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'deltas', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen_rows', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'lengths', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'results', 'row', 'row_number', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'warn_only'], ['DataError', 'Optional', 'Path', 'SeedTriage', 'add_argument', 'append', 'args', 'breach', 'c', 'check', 'closure', 'default', 'directory', 'frozen', 'get', 'i', 'len', 'lines', 'list', 'outcome', 'parser', 'result', 'results_dir', 'rows', 'seed', 'self', 'times', 'verified'], ['anomalies', 'float', 'int', 'path', 'str', 'thresholds', 'triage'], ['r']])
        self.assertEqual(self.band_counts, [93, 28, 7, 1])
        self.assertEqual(self.top_elig, [['r', 35, 0.761762315332], ['triage', 31, 0.718618307034], ['int', 29, 0.694274705561], ['str', 26, 0.653860214762], ['thresholds', 24, 0.624067455516], ['anomalies', 22, 0.591776536096], ['float', 20, 0.556783506581], ['path', 19, 0.538205569731], ['DataError', 16, 0.47779305947], ['append', 15, 0.455991179249]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 0.114013850477], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.114013850477], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.114013850477], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.114013850477], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.114013850477], ['DEFAULT_TORQUE_CAP', 3, 0.114013850477], ['TORQUE_COLUMNS', 3, 0.114013850477], ['_runs', 3, 0.114013850477], ['bad', 3, 0.114013850477], ['beside_script', 3, 0.114013850477]])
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
