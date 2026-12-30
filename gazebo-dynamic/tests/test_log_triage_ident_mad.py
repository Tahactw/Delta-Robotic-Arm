"""Identifier-mad parity for log_triage.py (Issue #4791, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median/MAD type-7 Q(0.5); scaled MAD 1.4826*MAD; mean absolute deviations
about median/mean; population std; ratios per Issue formulas/edge cases
(n==0, med==0, s==0, scaled MAD==0 beyond rule).
Code-only divergence pinned: no identifier-mad anchors in repo Markdown.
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
    n = len(fs)
    h = (n - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    if n == 0:
        return (0.0,) * 10 + (0, 0, 0, [], [], 0, 0, 0, [], [0.0] * 3)
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    dev = {k: abs(v - med) for k, v in freq.items()}
    mad = _q50(sorted(dev.values()))
    scaled = 1.4826 * mad
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    below = sorted(k for k, v in freq.items() if v < med)
    equal = sum(1 for v in freq.values() if v == med)
    above = sorted(k for k, v in freq.items() if v > med)
    if scaled == 0:
        beyond = sorted(k for k, d in dev.items() if d > 0)
    else:
        beyond = sorted(k for k, d in dev.items() if d > 3 * scaled)
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    return (
        round(mu, 12), round(med, 12), round(mad, 12), round(scaled, 12),
        round(sum(dev.values()) / n, 12),
        round(sum(abs(f - mu) for f in fs) / n, 12), round(s, 12),
        round(mad / med, 12) if med else 0.0,
        round(scaled / med, 12) if med else 0.0,
        round(scaled / s, 12) if s else 0.0,
        len(below), equal, len(above), below, above,
        sum(1 for d in dev.values() if d <= mad),
        sum(1 for d in dev.values() if d <= scaled),
        len(beyond), beyond, top)


class TestLogTriageIdentMad(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.mad, cls.scaled_mad,
         cls.mean_abs_dev_median, cls.mean_abs_dev_mean, cls.pop_std,
         cls.mad_med_ratio, cls.scaled_mad_med_ratio,
         cls.scaled_mad_std_ratio, cls.below, cls.equal, cls.above,
         cls.below_ids, cls.above_ids, cls.within_mad, cls.within_scaled,
         cls.beyond, cls.beyond_ids, cls.top_shares) = _profile(cls.freq)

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

    def test_mad_profile(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.mad, 2.0)
        self.assertEqual(self.scaled_mad, 2.9652)
        self.assertEqual(self.mean_abs_dev_median, 3.256038647343)
        self.assertEqual(self.mean_abs_dev_mean, 3.561483348503)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.mad_med_ratio, 0.666666666667)
        self.assertEqual(self.scaled_mad_med_ratio, 0.9884)
        self.assertEqual(self.scaled_mad_std_ratio, 0.550384911876)

    def test_median_split_within_beyond_top_bottom_fof(self):
        self.assertEqual(self.below, 78)
        self.assertEqual(self.equal, 27)
        self.assertEqual(self.above, 102)
        self.assertEqual(self.below_ids, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'cl', 'classify', 'csv', 'dataclass', 'default_factory', 'description', 'dumps', 'enumerate', 'exists', 'exit', 'field', 'file', 'flag', 'flags', 'gap_limit', 'handle', 'indent', 'index', 'is_dir', 'isfinite', 'kwargs', 'loads', 'map', 'math', 'median', 'nargs', 'newline', 'object', 'open', 'parent', 'parse_args', 'parse_seeds', 'property', 'read_text', 'render_text', 'resolve', 'sorted_count', 'split', 'splitlines', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'values', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.above_ids, ['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', '_parse_finite', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_warn_mm', 'closure_warn_rows', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'fieldnames', 'final_outside_box', 'float', 'frozen', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'ok', 'outcome', 'parser', 'path', 'pose', 'previous', 'print', 'r', 'range', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'tuple', 'type', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.within_mad, 145)
        self.assertEqual(self.within_scaled, 145)
        self.assertEqual(self.beyond, 20)
        self.assertEqual(self.beyond_ids, ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'int', 'list', 'parser', 'path', 'r', 'seed', 'self', 'str', 'thresholds', 'triage'])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_mad_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-mad" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
