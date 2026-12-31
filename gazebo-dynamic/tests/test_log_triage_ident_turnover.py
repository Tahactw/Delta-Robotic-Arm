"""Identifier-turnover parity for log_triage.py (Issue #5181, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Split occurrence sequence into 4 contiguous quartile segments as evenly
as possible (sizes differ by at most 1, earlier segments get remainder).
Per segment: [count, distinct, distinct/count ratio, sorted distinct list,
top-5 [identifier, freq] by freq desc, identifier asc].
Per unordered segment pair (6): [i, j, intersection, union, Jaccard,
Sorensen-Dice, Simpson overlap, Bray-Curtis dissimilarity on frequency
vectors over union, Morisita-Horn similarity, cosine similarity],
empty cases 0.0 as specified in Issue, floats rounded to 12dp.
Also: identifiers in all 4 / exactly 1 segment, k=1..4 presence counts,
mean pairwise Jaccard/Bray-Curtis, first-half vs second-half
Jaccard/Bray-Curtis. Lists f_i>mu, f_i==mu, f_i<mu.
Code-only divergence pinned: no identifier-turnover anchors in Markdown.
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
    for idx, node in enumerate(ast.walk(tree)):
        value = None
        if isinstance(node, ast.Name):
            value = node.id
        elif isinstance(node, ast.arg):
            value = node.arg
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            value = node.name
        elif isinstance(node, ast.Attribute):
            value = node.attr
        elif isinstance(node, ast.keyword) and node.arg is not None:
            value = node.arg
        if value is not None:
            out.append((getattr(node, "lineno", 0), getattr(node, "col_offset", 0), idx, value))
    return [v for _, _, _, v in sorted(out)]


def _q50(fs):
    if not fs:
        return 0.0
    h = (len(fs) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])

def _profile(seq, freq):
    total = len(seq)
    n = len(freq)
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    base, rem = divmod(total, 4)
    sizes = [base + (1 if i < rem else 0) for i in range(4)]
    segs, pos = [], 0
    for sz in sizes:
        segs.append(seq[pos:pos + sz]); pos += sz
    seg_freq = [collections.Counter(s) for s in segs]
    seg_sets = [set(s) for s in segs]
    segments = []
    for s, f in zip(segs, seg_freq):
        top5 = [[k, v] for k, v in sorted(f.items(), key=lambda kv: (-kv[1], kv[0]))[:5]]
        segments.append([len(s), len(f), r(len(f) / len(s)) if s else 0.0, sorted(f), top5])
    def pair(a, b):
        A, B = seg_sets[a], seg_sets[b]
        fa, fb = seg_freq[a], seg_freq[b]
        inter, union = len(A & B), len(A | B)
        jac = inter / union if union else 0.0
        dice = 2 * inter / (len(A) + len(B)) if (len(A) + len(B)) else 0.0
        simp = inter / min(len(A), len(B)) if min(len(A), len(B)) else 0.0
        keys = A | B
        den = sum(fa.values()) + sum(fb.values())
        bc = sum(abs(fa.get(k, 0) - fb.get(k, 0)) for k in keys) / den if den else 0.0
        if not fa or not fb:
            mh = 0.0
        else:
            sa, sb = sum(fa.values()), sum(fb.values())
            mh = (2 * sum(fa.get(k, 0) * fb.get(k, 0) for k in keys)
                  / ((sum(v * v for v in fa.values()) / sa ** 2
                      + sum(v * v for v in fb.values()) / sb ** 2) * sa * sb))
        na = math.sqrt(sum(v * v for v in fa.values()))
        nb = math.sqrt(sum(v * v for v in fb.values()))
        cos = sum(fa.get(k, 0) * fb.get(k, 0) for k in keys) / (na * nb) if na and nb else 0.0
        return [a + 1, b + 1, inter, union, r(jac), r(dice), r(simp), r(bc), r(mh), r(cos)]
    pairs = [pair(a, b) for a in range(4) for b in range(a + 1, 4)]
    presence = {x: sum(1 for s in seg_sets if x in s) for x in freq}
    all4 = sorted(x for x, c in presence.items() if c == 4)
    exactly1 = sorted(x for x, c in presence.items() if c == 1)
    kcounts = [sum(1 for c in presence.values() if c == k) for k in range(1, 5)]
    mean_j = r(sum(p[4] for p in pairs) / 6) if pairs else 0.0
    mean_bc = r(sum(p[7] for p in pairs) / 6) if pairs else 0.0
    first, second = seq[:sizes[0] + sizes[1]], seq[sizes[0] + sizes[1]:]
    # half metrics via temporary segment swap
    saved_sets, saved_freq = seg_sets[:], seg_freq[:]
    seg_sets[0], seg_sets[1] = set(first), set(second)
    seg_freq[0], seg_freq[1] = collections.Counter(first), collections.Counter(second)
    half = pair(0, 1)
    seg_sets[:], seg_freq[:] = saved_sets, saved_freq
    if n == 0 or total == 0:
        return (segments, pairs, all4, exactly1, kcounts, mean_j, mean_bc,
                half[4], half[7], 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return (segments, pairs, all4, exactly1, kcounts, mean_j, mean_bc,
            half[4], half[7], r(mu), r(med), r(s), lists,
            [len(x) for x in lists], top)


class TestLogTriageIdentTurnover(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.segments, cls.pairs, cls.all4, cls.exactly1, cls.kcounts,
         cls.mean_j, cls.mean_bc, cls.half_j, cls.half_bc, cls.mean,
         cls.median, cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.ids, cls.freq)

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

    def test_turnover_profile(self):
        self.assertEqual(self.segments, [[266, 100, 0.375939849624, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'Optional', 'Path', 'REQUIRED_COLUMNS', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', 'TypeError', 'UnicodeDecodeError', 'ValueError', '_parse_finite', '_runs', 'anomalies', 'append', 'bool', 'burst_rows', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'dataclass', 'default_factory', 'dict', 'encoding', 'entry', 'events', 'exc', 'exists', 'field', 'final', 'final_outside_box', 'flag', 'flags', 'float', 'frozen', 'get', 'int', 'isfinite', 'isinstance', 'json', 'key', 'len', 'lengths', 'list', 'loads', 'math', 'max', 'max_saturation_pct', 'missed_pick', 'missing_events', 'name', 'object', 'path', 'property', 'raw', 'read_text', 'result', 'row_number', 'rows', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'seed', 'self', 'sorted_count', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'strip', 'sum', 'thresholds', 'torque_cap', 'triage', 'triage_control_log', 'triage_result_json', 'unsorted', 'validate', 'value', 'values', 'verified'], [['int', 21], ['self', 14], ['path', 10], ['DataError', 9], ['float', 9]]], [266, 95, 0.357142857143, ['DataError', 'DictReader', 'Error', 'FROZEN_COLUMNS', 'OSError', 'Optional', 'Path', 'REQUIRED_COLUMNS', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', 'UnicodeDecodeError', '_parse_finite', '_runs', 'a', 'abs', 'all', 'anomalies', 'any', 'append', 'b', 'bool', 'breach', 'burst_rows', 'c', 'classify', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'csv', 'd', 'deltas', 'dict', 'encoding', 'enumerate', 'exc', 'fieldnames', 'float', 'frozen_rows', 'gap_limit', 'get', 'handle', 'index', 'int', 'join', 'len', 'lines', 'list', 'max', 'max_saturation_pct', 'median', 'missed_pick', 'missing', 'newline', 'open', 'path', 'positive', 'previous', 'r', 'reader', 'render_text', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'str', 'sum', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_control_log', 'triage_result_json', 'triage_seed', 'v', 'zip'], [['triage', 25], ['thresholds', 13], ['c', 10], ['path', 9], ['anomalies', 7]]], [266, 83, 0.312030075188, ['Optional', 'Path', 'SeedTriage', 'Sequence', 'TemporaryDirectory', 'Thresholds', '_write_fixture', 'anomalies', 'append', 'bad', 'bool', 'breach', 'burst', 'burst_rows', 'check', 'checks', 'cl', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'cubes', 'detail', 'directory', 'dumps', 'encoding', 'enumerate', 'final_outside_box', 'float', 'frozen', 'i', 'int', 'isolated', 'join', 'json', 'kwargs', 'len', 'lines', 'list', 'map', 'max_saturation_pct', 'missed', 'missed_pick', 'missing_events', 'name', 'ok', 'outcome', 'pose', 'r', 'range', 'result', 'results', 'rows', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'seed', 'self_test', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 't', 'tau', 'taus', 'tempfile', 'thresholds', 'times', 'tmp', 'torque_cap', 'triage_seed', 'tuple', 'unsorted', 'verdict', 'verified', 'warn_only', 'write_text', 'zip'], [['r', 27], ['str', 11], ['anomalies', 10], ['i', 9], ['closure', 8]]], [265, 99, 0.37358490566, ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'Sequence', 'Thresholds', 'ValueError', '__doc__', '__file__', '__name__', '_write_fixture', 'action', 'add_argument', 'anomalies', 'any', 'append', 'argparse', 'args', 'argv', 'asdict', 'beside_script', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'default', 'description', 'detail', 'directory', 'dumps', 'entry', 'exc', 'exit', 'failed', 'file', 'float', 'frozen', 'help', 'i', 'indent', 'int', 'is_dir', 'isolated', 'json', 'len', 'list', 'main', 'max_saturation_pct', 'name', 'nargs', 'ok', 'outcome', 'parent', 'parse_args', 'parse_seeds', 'parser', 'part', 'payload', 'print', 'r', 'range', 'raw', 'render_text', 'resolve', 'results', 'results_dir', 'saturated_rows', 'saturation_max_run', 'seed', 'seeds', 'self_test', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_rows', 'stderr', 'str', 'strip', 'sys', 'thresholds', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'validate', 'verified'], [['args', 12], ['parser', 12], ['add_argument', 10], ['str', 10], ['default', 8]]]])
        self.assertEqual(self.pairs, [[1, 2, 54, 141, 0.382978723404, 0.553846153846, 0.568421052632, 0.665413533835, 0.327205882353, 0.32759971736], [1, 3, 43, 140, 0.307142857143, 0.469945355191, 0.518072289157, 0.778195488722, 0.168519602106, 0.169235243101], [1, 4, 41, 158, 0.259493670886, 0.412060301508, 0.414141414141, 0.747645951036, 0.228489666334, 0.22942861738], [2, 3, 44, 134, 0.328358208955, 0.494382022472, 0.530120481928, 0.699248120301, 0.261039686976, 0.261281812865], [2, 4, 35, 159, 0.220125786164, 0.360824742268, 0.368421052632, 0.792843691149, 0.1756018305, 0.177317787817], [3, 4, 44, 138, 0.31884057971, 0.483516483516, 0.530120481928, 0.638418079096, 0.412851230694, 0.41976475722]])
        self.assertEqual(self.all4, ['Optional', 'Path', 'Sequence', 'Thresholds', 'anomalies', 'append', 'burst_rows', 'float', 'int', 'len', 'list', 'max_saturation_pct', 'saturated_rows', 'saturation_max_run', 'seed', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_rows', 'str', 'thresholds', 'torque_cap'])
        self.assertEqual(self.exactly1, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'a', 'abs', 'action', 'add_argument', 'all', 'argparse', 'args', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'burst', 'cl', 'classify', 'clean', 'column', 'csv', 'current', 'd', 'dataclass', 'default', 'default_factory', 'deltas', 'description', 'events', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'key', 'kwargs', 'lengths', 'loads', 'main', 'map', 'math', 'median', 'missed', 'missing', 'nargs', 'newline', 'object', 'open', 'parent', 'parse_args', 'parse_seeds', 'parser', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'read_text', 'reader', 'resolve', 'row', 'saturated', 'saturation_runs', 'seeds', 'self', 'sorted_count', 'split', 'splitlines', 'stale', 'statistics', 'stderr', 'sys', 't', 'tau', 'taus', 'tempfile', 'tmp', 'type', 'v', 'value', 'values', 'verdict', 'warn_only', 'write_text'])
        self.assertEqual(self.kcounts, [106, 54, 25, 22])
        self.assertEqual([self.mean_j, self.mean_bc, self.half_j, self.half_bc],
                         [0.302823304377, 0.720294144023, 0.347826086957, 0.663217309501])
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

    def test_no_documented_identifier_turnover_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-turnover" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
