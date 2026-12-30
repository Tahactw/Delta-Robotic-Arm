"""Identifier-tsallis parity for log_triage.py (Issue #5151, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Tsallis entropy for q in (0, 0.5, 1, 1.5, 2, 3, 4):
S_q=(1-sum p_i^q)/(q-1) for q!=1; S_1=-sum p_i*ln(p_i) (0.0 if n==0);
S_0=n-1 (0.0 if n==0). S_q,max=(1-n^(1-q))/(q-1) for q!=1, ln(n) for q==1
(0.0 if n<=1). Normalized S_q/S_q,max (0.0 if S_q,max==0).
D_q=(sum p_i^q)^(1/(1-q)) for q!=1, exp(S_1) for q==1, n for q==0
(0.0 if n==0). Rows pin per q in order:
[q, S_q, S_q,max, S_q/S_q,max, D_q, D_q/n (0.0 if n==0),
S_q-S_prev (0.0 for q=0)], floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu.
Code-only divergence pinned: no identifier-tsallis anchors in Markdown.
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
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    orders = (0, 0.5, 1, 1.5, 2, 3, 4)
    if n == 0 or total == 0:
        rows = [[q, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for q in orders]
        return rows, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0]
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    ps = [f / total for f in fs]
    rows = []
    prev = None
    for q in orders:
        if q == 0:
            sq = float(n - 1)
            smax = float(n - 1) if n > 1 else 0.0
            d = float(n)
        elif q == 1:
            sq = -sum(p * math.log(p) for p in ps)
            smax = math.log(n) if n > 1 else 0.0
            d = math.exp(sq)
        else:
            sp = sum(p ** q for p in ps)
            sq = (1.0 - sp) / (q - 1.0)
            smax = (1.0 - n ** (1.0 - q)) / (q - 1.0) if n > 1 else 0.0
            d = sp ** (1.0 / (1.0 - q))
        norm = sq / smax if smax else 0.0
        diff = 0.0 if prev is None else sq - prev
        prev = sq
        rows.append([q, r(sq), r(smax), r(norm), r(d), r(d / n), r(diff)])
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return rows, r(mu), r(med), r(s), lists, [len(x) for x in lists], top


class TestLogTriageIdentTsallis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.rows, cls.mean, cls.median, cls.pop_std,
         cls.lists, cls.counts, cls.top_shares) = _profile(cls.freq)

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

    def test_tsallis_profile(self):
        self.assertEqual(self.rows, [[0, 206.0, 206.0, 1.0, 207.0, 1.0, 0.0], [0.5, 24.075904992995, 26.774989139876, 0.89919382851, 169.988205300928, 0.821199059425, -181.924095007005], [1, 4.940368146358, 5.332718793265, 0.926425776022, 139.821714941096, 0.675467221938, -19.135536846638], [1.5, 1.814539149972, 1.860990390629, 0.975039505367, 116.293515541123, 0.561804422904, -3.125828996386], [2, 0.989851933991, 0.995169082126, 0.994657040467, 98.540943577222, 0.476043205687, -0.824687215981], [3, 0.499912871094, 0.499988331116, 0.999849076432, 75.753703623719, 0.365959920888, -0.489939062898], [4, 0.333332013309, 0.333333295752, 0.99999615267, 63.207065065671, 0.305348140414, -0.166580857784]])
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'], [], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [62, 0, 145])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_tsallis_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-tsallis" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
