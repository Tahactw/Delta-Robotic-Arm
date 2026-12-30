"""Identifier-winsorized parity for log_triage.py (Issue #4821, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median type-7 Q(0.5). For alpha in 0.05/0.10/0.25, k=floor(alpha*n);
n==0 or k==0 edge per Issue (winsorized/trimmed mean=mu, winsorized
variance=population variance, thresholds 0.0, clipped counts/lists empty).
Otherwise L=f_(k+1), U=f_(n-k) (1-indexed sorted frequencies),
w_i=min(max(f_i,L),U), trimmed mean over f_(k+1)..f_(n-k).
Code-only divergence pinned: no identifier-winsorized anchors in repo Markdown.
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
        alphas = [dict(alpha=a, k=0, low=0.0, high=0.0, wins_mean=0.0,
                       wins_var=0.0, wins_std=0.0, trimmed_mean=0.0,
                       wins_ratio=0.0, trim_ratio=0.0, below_low=0,
                       equal_low=0, above_high=0, equal_high=0,
                       below_ids=[], above_ids=[])
                  for a in (0.05, 0.10, 0.25)]
        return 0.0, 0.0, 0.0, alphas, [0.0, 0.0, 0.0]
    mu = total / n
    fs = sorted(freq.values())
    var = sum((f - mu) ** 2 for f in fs) / n
    s = math.sqrt(var)
    alphas = []
    for alpha in (0.05, 0.10, 0.25):
        k = math.floor(alpha * n)
        if k == 0:
            alphas.append(dict(
                alpha=alpha, k=0, low=0.0, high=0.0, wins_mean=r(mu),
                wins_var=r(var), wins_std=r(s), trimmed_mean=r(mu),
                wins_ratio=r(mu / mu) if mu else 0.0,
                trim_ratio=r(mu / mu) if mu else 0.0, below_low=0,
                equal_low=0, above_high=0, equal_high=0,
                below_ids=[], above_ids=[]))
            continue
        low, high = fs[k], fs[n - k - 1]
        w = [min(max(f, low), high) for f in fs]
        wm = sum(w) / n
        wv = sum((x - wm) ** 2 for x in w) / n
        trimmed = sum(fs[k:n - k]) / (n - 2 * k)
        below = sorted(x for x, f in freq.items() if f < low)
        above = sorted(x for x, f in freq.items() if f > high)
        alphas.append(dict(
            alpha=alpha, k=k, low=r(float(low)), high=r(float(high)),
            wins_mean=r(wm), wins_var=r(wv), wins_std=r(math.sqrt(wv)),
            trimmed_mean=r(trimmed),
            wins_ratio=r(wm / mu) if mu else 0.0,
            trim_ratio=r(trimmed / mu) if mu else 0.0,
            below_low=len(below), equal_low=sum(1 for f in fs if f == low),
            above_high=len(above), equal_high=sum(1 for f in fs if f == high),
            below_ids=below, above_ids=above))
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return r(mu), r(_q50(fs)), r(s), alphas, top


class TestLogTriageIdentWinsorized(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std,
         cls.alphas, cls.top_shares) = _profile(cls.freq)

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

    def test_mean_median_std_top_shares(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_winsorized_profile_top_bottom_fof(self):
        self.assertEqual(self.alphas, [{'alpha': 0.05, 'k': 10, 'low': 1.0, 'high': 14.0, 'wins_mean': 4.666666666667, 'wins_var': 14.07729468599, 'wins_std': 3.751972106238, 'trimmed_mean': 4.363636363636, 'wins_ratio': 0.908748824083, 'trim_ratio': 0.849739160181, 'below_low': 0, 'equal_low': 38, 'above_high': 10, 'equal_high': 5, 'below_ids': [], 'above_ids': ['DataError', 'anomalies', 'append', 'float', 'int', 'path', 'r', 'str', 'thresholds', 'triage']}, {'alpha': 0.1, 'k': 20, 'low': 1.0, 'high': 11.0, 'wins_mean': 4.415458937198, 'wins_var': 10.126910779715, 'wins_std': 3.18228075124, 'trimmed_mean': 4.035928143713, 'wins_ratio': 0.859830667921, 'trim_ratio': 0.78592391886, 'below_low': 0, 'equal_low': 38, 'above_high': 20, 'equal_high': 1, 'below_ids': [], 'above_ids': ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'int', 'list', 'parser', 'path', 'r', 'seed', 'self', 'str', 'thresholds', 'triage']}, {'alpha': 0.25, 'k': 51, 'low': 2.0, 'high': 7.0, 'wins_mean': 4.057971014493, 'wins_var': 4.218861583701, 'wins_std': 2.053986753536, 'trimmed_mean': 3.628571428571, 'wins_ratio': 0.790216368768, 'trim_ratio': 0.70659857546, 'below_low': 38, 'equal_low': 40, 'above_high': 36, 'equal_high': 18, 'below_ids': ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'], 'above_ids': ['DataError', 'Optional', 'Path', 'SeedTriage', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'c', 'check', 'closure', 'default', 'directory', 'float', 'frozen', 'get', 'i', 'int', 'len', 'lines', 'list', 'outcome', 'parser', 'path', 'r', 'result', 'results_dir', 'rows', 'seed', 'self', 'str', 'thresholds', 'times', 'triage', 'verified']}])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_winsorized_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-winsorized" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
