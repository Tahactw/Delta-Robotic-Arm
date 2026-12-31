"""Identifier-rarefaction parity for log_triage.py (Issue #5091, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Sample sizes: sorted unique m in {1,2,3,5,10,25,50,floor(N/4),
floor(N/2),floor(3N/4),N} with 1<=m<=N (empty if N==0).
q_i=C(N-f_i,m)/C(N,m) (C(a,b)=0 if a<b or a<0), computed by the stable
product prod_k (a-k)/(N-k); E[S_m]=sum_i(1-q_i);
Heck Var(S_m)=sum_i q_i(1-q_i)+2*sum_{i<j}(q_ij-q_i*q_j),
q_ij=C(N-f_i-f_j,m)/C(N,m), grouped by equal frequencies;
sd=sqrt(max(Var,0)). Rows pin [m,E,Var,sd,E/n,E/m,increment vs prev m]
(0.0 increment for first m), floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-rarefaction anchors in Markdown.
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

def _q(a, total, m):
    # C(a,m)/C(total,m); 0 if a<m or a<0, stable product form
    if a < m or a < 0:
        return 0.0
    out = 1.0
    for k in range(m):
        out *= (a - k) / (total - k)
    return out


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    if n == 0 or total == 0:
        return ([], 0.0, 0.0, 0.0, [[] for _ in range(3)], [0] * 3,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    fof = collections.Counter(fs)
    ms = sorted({m for m in (1, 2, 3, 5, 10, 25, 50, total // 4,
                             total // 2, (3 * total) // 4, total)
                 if 1 <= m <= total})
    rows = []
    prev = None
    for m in ms:
        qf = {f: _q(total - f, total, m) for f in fof}
        expected = sum(c * (1 - qf[f]) for f, c in fof.items())
        var = sum(c * qf[f] * (1 - qf[f]) for f, c in fof.items())
        pair = 0.0
        items = sorted(fof.items())
        for i, (f, c) in enumerate(items):
            if c > 1:
                pair += (c * (c - 1) / 2) * (_q(total - 2 * f, total, m)
                                              - qf[f] * qf[f])
            for g, d in items[i + 1:]:
                pair += c * d * (_q(total - f - g, total, m)
                                 - qf[f] * qf[g])
        var += 2 * pair
        if abs(var) < 1e-12:
            var = 0.0
        sd = math.sqrt(max(var, 0.0))
        inc = 0.0 if prev is None else expected - prev
        rows.append([m, r(expected), r(var), r(sd),
                     r(expected / n) if n else 0.0, r(expected / m), r(inc)])
        prev = expected
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (rows, r(mu), r(med), r(s), lists,
            [len(x) for x in lists], top)


class TestLogTriageIdentRarefaction(unittest.TestCase):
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

    def test_rarefaction_profile(self):
        self.assertEqual(self.rows, [[1, 1.0, 0.0, 0.0, 0.004830917874, 1.0, 0.0], [2, 1.990783997959, 0.009131067347, 0.095556618544, 0.009617314, 0.99539199898, 0.990783997959], [3, 2.972499798638, 0.027039549809, 0.164437069449, 0.014359902409, 0.990833266213, 0.981715800679], [5, 4.909302660202, 0.087818895537, 0.29634253076, 0.023716437972, 0.98186053204, 1.936802861563], [10, 9.602385709308, 0.370326998902, 0.608544985109, 0.04638833676, 0.960238570931, 4.693083049107], [25, 22.539601691457, 2.03484701255, 1.426480638687, 0.108886964693, 0.901584067658, 12.937215982149], [50, 41.024072596169, 6.088259726434, 2.467439913439, 0.198183925585, 0.820481451923, 18.484470904712], [265, 127.869964280987, 24.127055516207, 4.911929917681, 0.617729296043, 0.482528167098, 86.845891684818], [531, 172.334440457761, 18.793734255556, 4.335174074424, 0.832533528781, 0.324546968847, 44.464476176773], [797, 194.466036600458, 9.257811672163, 3.042665225121, 0.939449452176, 0.243997536512, 22.131596142697], [1063, 207.0, 0.0, 0.0, 1.0, 0.194731890875, 12.533963399542]])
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

    def test_no_documented_identifier_rarefaction_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-rarefaction" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
