"""Identifier-midrange parity for log_triage.py (Issue #4941, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
fmin=min f_i, fmax=max f_i (both 0 if n==0); midrange M=(fmin+fmax)/2,
range R=fmax-fmin, half-range H=R/2. Pin M-mu, M-median, ratios
R/mu, M/mu, H/mu, R/(fmax+fmin), M/(mu+median) (0.0 if denominator 0),
mu-H, mu+H, M-H, M+H; floats rounded 12dp. Lists f_i<M, f_i==M, f_i>M,
|f_i-M|<=H/2, |f_i-M|>H/2 use exact comparisons before rounding.
Code-only divergence pinned: no identifier-midrange anchors in repo Markdown.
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
        return (0.0, 0.0, 0.0, 0, 0, 0.0, 0.0, 0.0, [0.0] * 2,
                [0.0] * 5, [0.0] * 4, [[] for _ in range(5)], [0] * 5,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    fmin, fmax = min(fs), max(fs)
    mid = (fmin + fmax) / 2
    rng = fmax - fmin
    half = rng / 2
    ratios = [rng / mu if mu else 0.0, mid / mu if mu else 0.0,
              half / mu if mu else 0.0,
              rng / (fmax + fmin) if (fmax + fmin) else 0.0,
              mid / (mu + med) if (mu + med) else 0.0]
    lists = [sorted(x for x, f in freq.items() if f < mid),
             sorted(x for x, f in freq.items() if f == mid),
             sorted(x for x, f in freq.items() if f > mid),
             sorted(x for x, f in freq.items() if abs(f - mid) <= half / 2),
             sorted(x for x, f in freq.items() if abs(f - mid) > half / 2)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), fmin, fmax, r(mid), r(float(rng)), r(half),
            [r(mid - mu), r(mid - med)], [r(x) for x in ratios],
            [r(mu - half), r(mu + half), r(mid - half), r(mid + half)],
            lists, [len(x) for x in lists], top)


class TestLogTriageIdentMidrange(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.fmin, cls.fmax,
         cls.midrange, cls.range_, cls.half_range, cls.diffs, cls.ratios,
         cls.bounds, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.freq)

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

    def test_midrange_profile(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.fmin, 1)
        self.assertEqual(self.fmax, 35)
        self.assertEqual(self.midrange, 18.0)
        self.assertEqual(self.range_, 34.0)
        self.assertEqual(self.half_range, 17.0)
        self.assertEqual(self.diffs, [12.864734299517, 15.0])
        self.assertEqual(self.ratios, [6.620884289746, 3.505174035748, 3.310442144873, 0.944444444444, 2.212589073634])
        self.assertEqual(self.bounds, [-11.864734299517, 22.135265700483, 1.0, 35.0])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'Optional', 'Path', 'REQUIRED_COLUMNS', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'Thresholds', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'add_argument', 'all', 'any', 'append', 'argparse', 'args', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'cl', 'classify', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'csv', 'cubes', 'current', 'd', 'dataclass', 'default', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'directory', 'dumps', 'encoding', 'entry', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen', 'frozen_rows', 'gap_limit', 'get', 'handle', 'help', 'i', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'join', 'json', 'key', 'kwargs', 'len', 'lengths', 'lines', 'list', 'loads', 'main', 'map', 'math', 'max', 'max_saturation_pct', 'median', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'nargs', 'newline', 'object', 'ok', 'open', 'outcome', 'parent', 'parse_args', 'parse_seeds', 'parser', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'raw', 'read_text', 'reader', 'render_text', 'resolve', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sum', 'sys', 't', 'tau', 'taus', 'tempfile', 'times', 'tmp', 'torque_cap', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'validate', 'value', 'values', 'verdict', 'verified', 'warn_only', 'write_text', 'zip'], [], ['anomalies', 'float', 'int', 'path', 'r', 'str', 'thresholds', 'triage'], ['DataError', 'add_argument', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'get', 'i', 'list', 'parser', 'path', 'result', 'seed', 'self', 'str', 'thresholds', 'times'], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'Optional', 'Path', 'REQUIRED_COLUMNS', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'Thresholds', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'checks', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'csv', 'cubes', 'current', 'd', 'dataclass', 'default', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'entry', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'int', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'join', 'json', 'key', 'kwargs', 'len', 'lengths', 'lines', 'loads', 'main', 'map', 'math', 'max', 'max_saturation_pct', 'median', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'nargs', 'newline', 'object', 'ok', 'open', 'outcome', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'r', 'range', 'raw', 'read_text', 'reader', 'render_text', 'resolve', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sum', 'sys', 't', 'tau', 'taus', 'tempfile', 'tmp', 'torque_cap', 'triage', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'validate', 'value', 'values', 'verdict', 'verified', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [199, 0, 8, 21, 186])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_midrange_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-midrange" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
