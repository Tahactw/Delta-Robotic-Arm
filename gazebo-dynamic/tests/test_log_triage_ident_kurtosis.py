"""Identifier-kurtosis parity for log_triage.py (Issue #4761, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median type-7 Q(0.5); population central moments m2/m4, pop std s,
Pearson beta2, excess g2, adjusted Fisher G2, sqrt(beta2), m4/(s**4)
per Issue formulas/edge cases (n==0, m2==0, s==0, n<=3).
Below/equal/above mean by exact rational comparison f_i*n vs N.
Code-only divergence pinned: no identifier-kurtosis anchors in repo Markdown.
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


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    if n == 0:
        return (0.0,) * 10 + (0, 0, 0, [], [], [0.0] * 3)
    mu = total / n
    fs = sorted(freq.values())
    h = (n - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    median = fs[lo] + (h - lo) * (fs[hi] - fs[lo])
    m2 = sum((f - mu) ** 2 for f in fs) / n
    m4 = sum((f - mu) ** 4 for f in fs) / n
    s = math.sqrt(m2)
    beta2 = m4 / (m2 ** 2) if m2 else 0.0
    g2 = beta2 - 3 if m2 else 0.0
    adj = ((n - 1) / ((n - 2) * (n - 3))) * ((n + 1) * g2 + 6) if n > 3 and m2 else 0.0
    sqrt_beta2 = math.sqrt(beta2) if m2 else 0.0
    via_s = m4 / (s ** 4) if s else 0.0
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    below = sorted(k for k, v in freq.items() if v * n < total)
    equal = sum(1 for v in freq.values() if v * n == total)
    above = sorted(k for k, v in freq.items() if v * n > total)
    return (
        round(mu, 12), round(median, 12), round(m2, 12), round(m4, 12),
        round(s, 12), round(beta2, 12), round(g2, 12), round(adj, 12),
        round(sqrt_beta2, 12), round(via_s, 12),
        len(below), equal, len(above), below, above, top)


class TestLogTriageIdentKurtosis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.m2, cls.m4, cls.pop_std, cls.beta2,
         cls.g2, cls.G2, cls.sqrt_beta2, cls.beta2_via_s,
         cls.below, cls.equal, cls.above,
         cls.below_ids, cls.above_ids, cls.top_shares) = _profile(cls.freq)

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

    def test_moments_and_kurtosis(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.m2, 29.025181451142)
        self.assertEqual(self.m4, 10335.181999291524)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.beta2, 12.267843921129)
        self.assertEqual(self.g2, 9.267843921129)
        self.assertEqual(self.G2, 9.525217033299)
        self.assertEqual(self.sqrt_beta2, 3.502548203969)
        self.assertEqual(self.beta2_via_s, 12.267843921129)
        self.assertEqual(self.beta2_via_s, self.beta2)

    def test_mean_split_top_bottom_and_fof(self):
        self.assertEqual(self.below, 145)
        self.assertEqual(self.equal, 0)
        self.assertEqual(self.above, 62)
        self.assertEqual(self.below_ids, ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip'])
        self.assertEqual(self.above_ids, ['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_kurtosis_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-kurtosis" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
