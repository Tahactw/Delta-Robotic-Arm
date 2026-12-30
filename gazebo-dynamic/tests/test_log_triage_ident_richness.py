"""Identifier-richness parity for log_triage.py (Issue #5031, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct (S_obs), N=total, f_i freq, F_k=#distinct with f_i==k,
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Estimators: Chao1=n+F1^2/(2F2) (bias-corrected form if F2==0);
Chao1-BC=n+F1(F1-1)/(2(F2+1)); jackknife1=n+F1(N-1)/N;
jackknife2=n+F1(2N-3)/N-F2(N-2)^2/(N(N-1)); Good-Turing C=1-F1/N;
ACE rare f_i<=10, S_rare, S_abund=n-S_rare, N_rare=sum rare f_i,
C_ace=1-F1/N_rare, gamma2=max(S_rare/C_ace*sum(k(k-1)F_k,k=1..10)/
(N_rare(N_rare-1))-1,0), ACE=S_abund+S_rare/C_ace+F1/C_ace*gamma2.
Each 0.0 if denominator 0/undefined (N<=1 jackknife2/ACE; C_ace==0
ACE/gamma2 0.0). Ratios Chao1/n,Chao1-BC/n,jack1/n,jack2/n,ACE/n,
F1/n,F2/n,(Chao1-n)/n (0.0 if denominator 0); floats 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-richness anchors in Markdown.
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
        return ([0.0] * 8, [0] * 6, 0.0, 0.0, 0.0, [0.0] * 8,
                [[] for _ in range(3)], [0] * 3, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    big_f = collections.Counter(fs)
    f1, f2, f3 = big_f.get(1, 0), big_f.get(2, 0), big_f.get(3, 0)
    chao_bc = n + f1 * (f1 - 1) / (2 * (f2 + 1))
    chao = n + f1 * f1 / (2 * f2) if f2 else chao_bc
    jack1 = n + f1 * (total - 1) / total if total else 0.0
    jack2 = (n + f1 * (2 * total - 3) / total
             - f2 * (total - 2) ** 2 / (total * (total - 1))) if total > 1 else 0.0
    cover = 1 - f1 / total if total else 0.0
    rare = [f for f in fs if f <= 10]
    s_rare, s_abund, n_rare = len(rare), n - len(rare), sum(rare)
    c_ace = 1 - f1 / n_rare if n_rare else 0.0
    if n_rare > 1 and c_ace:
        gamma2 = max(s_rare / c_ace * sum(k * (k - 1) * big_f.get(k, 0)
                     for k in range(1, 11)) / (n_rare * (n_rare - 1)) - 1, 0)
        ace = s_abund + s_rare / c_ace + f1 / c_ace * gamma2
    else:
        gamma2, ace = 0.0, 0.0
    estimators = [chao, chao_bc, jack1, jack2, cover, ace, c_ace, gamma2]
    ratios = [chao / n, chao_bc / n, jack1 / n, jack2 / n, ace / n,
              f1 / n, f2 / n, (chao - n) / n]
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return ([r(x) for x in estimators], [s_rare, s_abund, n_rare, f1, f2, f3],
            r(mu), r(med), r(s), [r(x) for x in ratios], lists,
            [len(x) for x in lists], top)


class TestLogTriageIdentRichness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.estimators, cls.ints, cls.mean, cls.median, cls.pop_std,
         cls.ratios, cls.lists, cls.counts, cls.top_shares) = _profile(cls.freq)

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

    def test_richness_profile(self):
        self.assertEqual(self.estimators, [225.05, 224.146341463415, 244.964252116651, 243.0056089701, 0.964252116651, 227.196890702591, 0.944363103953, 0.229598308668])
        self.assertEqual(self.ints, [186, 21, 683, 38, 40, 27])
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.ratios, [1.087198067633, 1.082832567456, 1.183402184138, 1.173940139952, 1.097569520302, 0.183574879227, 0.193236714976, 0.087198067633])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'], [], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [62, 0, 145])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_richness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-richness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
