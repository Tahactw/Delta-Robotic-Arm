"""Identifier-harmonic parity for log_triage.py (Issue #4851, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
H=n/sum(1/f_i), G=exp(mean ln f_i), mu=N/n, median type-7 Q(0.5),
Q=sqrt(mean f_i^2), C=sum(f_i^2)/sum(f_i), population std; ratios
H/mu,G/mu,median/mu,Q/mu,C/mu,H/G,G/median (0.0 if denominator 0),
floats rounded 12dp. Bands f<H, H<=f<G, G<=f<mu, mu<=f<Q, f>=Q use
exact comparisons before rounding; empty if n==0.
Code-only divergence pinned: no identifier-harmonic anchors in repo Markdown.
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
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, [0.0] * 7,
                [[] for _ in range(5)], [0] * 5, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    var = sum((f - mu) ** 2 for f in fs) / n
    s = math.sqrt(var)
    harm = n / sum(1 / f for f in fs)
    geo = math.exp(sum(math.log(f) for f in fs) / n)
    quad = math.sqrt(sum(f * f for f in fs) / n)
    contra = sum(f * f for f in fs) / total if total else 0.0
    ratio = lambda a, b: r(a / b) if b else 0.0
    ratios = [ratio(harm, mu), ratio(geo, mu), ratio(med, mu),
              ratio(quad, mu), ratio(contra, mu), ratio(harm, geo),
              ratio(geo, med)]
    bands = [sorted(x for x, f in freq.items() if f < harm),
             sorted(x for x, f in freq.items() if harm <= f < geo),
             sorted(x for x, f in freq.items() if geo <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < quad),
             sorted(x for x, f in freq.items() if f >= quad)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(harm), r(geo), r(mu), r(med), r(quad), r(contra), r(s),
            ratios, bands, [len(b) for b in bands], top)


class TestLogTriageIdentHarmonic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.harmonic, cls.geometric, cls.mean, cls.median, cls.quadratic,
         cls.contraharmonic, cls.pop_std, cls.ratios, cls.bands,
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

    def test_means_median_std_ratios_top_shares(self):
        self.assertEqual(self.harmonic, 2.492110392874)
        self.assertEqual(self.geometric, 3.480443470436)
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.quadratic, 7.442858003865)
        self.assertEqual(self.contraharmonic, 10.787394167451)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.ratios, [0.485293369073, 0.677753338081, 0.584195672625, 1.449361812606, 2.10064966384, 0.716032429213, 1.160147823479])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['ArgumentParser', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'cl', 'classify', 'csv', 'dataclass', 'default_factory', 'description', 'dumps', 'enumerate', 'exists', 'exit', 'field', 'file', 'flag', 'flags', 'gap_limit', 'handle', 'indent', 'index', 'is_dir', 'isfinite', 'kwargs', 'loads', 'map', 'math', 'median', 'nargs', 'newline', 'object', 'open', 'parent', 'parse_args', 'parse_seeds', 'property', 'read_text', 'render_text', 'resolve', 'sorted_count', 'split', 'splitlines', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'values', 'verdict', 'write_text', 'zip'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'TORQUE_COLUMNS', '_runs', 'bad', 'beside_script', 'clean', 'closure_max_mm', 'column', 'events', 'exc', 'failed', 'final', 'frozen_rows', 'missing', 'missing_events', 'part', 'payload', 'positive', 'reader', 'self_test', 'triage_seed', 'unsorted'], ['_parse_finite', '_write_fixture', 'bool', 'burst', 'closure_breach_episodes', 'closure_breach_rows', 'closure_warn_rows', 'deltas', 'detail', 'dict', 'encoding', 'fieldnames', 'final_outside_box', 'help', 'isinstance', 'isolated', 'json', 'key', 'lengths', 'max', 'ok', 'pose', 'previous', 'print', 'range', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'tuple', 'v', 'warn_only'], ['Sequence', 'Thresholds', 'burst_rows', 'checks', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'entry', 'join', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'raw', 'results', 'row', 'row_number', 'stale_gap_factor', 'sum', 'taus', 'torque_cap', 'type', 'value'], ['DataError', 'Optional', 'Path', 'SeedTriage', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'c', 'check', 'closure', 'default', 'directory', 'float', 'frozen', 'get', 'i', 'int', 'len', 'lines', 'list', 'outcome', 'parser', 'path', 'r', 'result', 'results_dir', 'rows', 'seed', 'self', 'str', 'thresholds', 'times', 'triage', 'verified']])
        self.assertEqual(self.band_counts, [78, 27, 40, 26, 36])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_harmonic_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-harmonic" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
