"""Identifier-lmoment parity for log_triage.py (Issue #4911, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Frequencies sorted ascending x_(1)<=...<=x_(n); unbiased PWM
b_r=(1/n)*sum_i [C(i-1,r)/C(n-1,r)]*x_(i), r in [0,1,2,3], i 1-indexed,
b_r=0.0 if n<=r. L1=b0, L2=2*b1-b0, L3=6*b2-6*b1+b0,
L4=20*b3-30*b2+12*b1-b0; tau=L2/L1, tau3=L3/L2, tau4=L4/L2
(0.0 if denominator 0); L2/mu,L3/mu,L4/mu (0.0 if mu==0), mu-L2, mu+L2;
floats rounded 12dp. Bands f<mu-L2, mu-L2<=f<mu, mu<=f<mu+L2,
f>=mu+L2 use exact comparisons before rounding; empty if n==0.
Code-only divergence pinned: no identifier-lmoment anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "log_triage.py"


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
        return (0.0, 0.0, 0.0, [0.0] * 4, [0.0] * 4, [0.0] * 3,
                [0.0] * 3, 0.0, 0.0, [[] for _ in range(4)], [0] * 4,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    b = []
    for rr in range(4):
        if n <= rr:
            b.append(0.0)
        else:
            b.append(sum((math.comb(i, rr) / math.comb(n - 1, rr)) * fs[i]
                         for i in range(n)) / n)
    L = [b[0], 2 * b[1] - b[0], 6 * b[2] - 6 * b[1] + b[0],
         20 * b[3] - 30 * b[2] + 12 * b[1] - b[0]]
    ratios = [L[1] / L[0] if L[0] else 0.0,
              L[2] / L[1] if L[1] else 0.0,
              L[3] / L[1] if L[1] else 0.0]
    over = [L[i] / mu if mu else 0.0 for i in (1, 2, 3)]
    lo, hi = mu - L[1], mu + L[1]
    bands = [sorted(x for x, f in freq.items() if f < lo),
             sorted(x for x, f in freq.items() if lo <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < hi),
             sorted(x for x, f in freq.items() if f >= hi)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), [r(x) for x in b], [r(x) for x in L],
            [r(x) for x in ratios], [r(x) for x in over], r(lo), r(hi),
            bands, [len(x) for x in bands], top)


class TestLogTriageIdentLmoment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.b, cls.L, cls.ratios,
         cls.over_mu, cls.mu_minus_L2, cls.mu_plus_L2, cls.bands,
         cls.band_counts, cls.top_shares) = _profile(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 35)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['r'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])

    def test_lmoments_ratios(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.b, [5.135265700483, 3.784531682379, 3.103657793015, 2.672575522331])
        self.assertEqual(self.L, [5.135265700483, 2.433797664275, 1.050022364301, 0.620891144228])
        self.assertEqual(self.ratios, [0.473938021171, 0.431433713539, 0.255112063481])
        self.assertEqual(self.over_mu, [0.473938021171, 0.204472840461, 0.120907306543])
        self.assertEqual(self.mu_minus_L2, 2.701468036208)
        self.assertEqual(self.mu_plus_L2, 7.569063364758)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['ArgumentParser', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'cl', 'classify', 'csv', 'dataclass', 'default_factory', 'description', 'dumps', 'enumerate', 'exists', 'exit', 'field', 'file', 'flag', 'flags', 'gap_limit', 'handle', 'indent', 'index', 'is_dir', 'isfinite', 'kwargs', 'loads', 'map', 'math', 'median', 'nargs', 'newline', 'object', 'open', 'parent', 'parse_args', 'parse_seeds', 'property', 'read_text', 'render_text', 'resolve', 'sorted_count', 'split', 'splitlines', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'values', 'verdict', 'write_text', 'zip'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'TORQUE_COLUMNS', '_parse_finite', '_runs', '_write_fixture', 'bad', 'beside_script', 'bool', 'burst', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'deltas', 'detail', 'dict', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen_rows', 'help', 'isinstance', 'isolated', 'json', 'key', 'lengths', 'max', 'missing', 'missing_events', 'ok', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'reader', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'triage_seed', 'tuple', 'unsorted', 'v', 'warn_only'], ['Sequence', 'Thresholds', 'burst_rows', 'checks', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'entry', 'join', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'raw', 'results', 'row', 'row_number', 'stale_gap_factor', 'sum', 'taus', 'torque_cap', 'type', 'value'], ['DataError', 'Optional', 'Path', 'SeedTriage', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'c', 'check', 'closure', 'default', 'directory', 'float', 'frozen', 'get', 'i', 'int', 'len', 'lines', 'list', 'outcome', 'parser', 'path', 'r', 'result', 'results_dir', 'rows', 'seed', 'self', 'str', 'thresholds', 'times', 'triage', 'verified']])
        self.assertEqual(self.band_counts, [78, 67, 26, 36])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_lmoment_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-lmoment" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
