"""Identifier-consonant-cluster parity for log_triage.py (Issue #4371, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Consonants are exactly ASCII letters except aeiouAEIOU (y/Y counts as a
consonant; digits and _ break runs). A consonant cluster is a maximal
contiguous run of consonants with length >= 2; a consonant-cluster
identifier contains at least one such cluster (cluster strings as-is case).
Code-only divergence pinned: no identifier-consonant-cluster anchors in repo
Markdown.
"""
import ast
import collections
import pathlib
import re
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


def _runs(s):
    return re.findall(r"[bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ]+", s)


def _clusters(s):
    return [r for r in _runs(s) if len(r) >= 2]


def _maxrun(s):
    return max((len(r) for r in _runs(s)), default=0)


class TestLogTriageIdentConsonantCluster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.vc = [s for s in cls.ids if _clusters(s)]
        cls.vcd = sorted(set(cls.vc))

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.vc), 765)
        self.assertEqual(len(self.vcd), 154)
        self.assertEqual(len(self.ids) - len(self.vc), 298)
        self.assertEqual(
            sum(len(_clusters(x)) for x in self.ids), 1143)

    def test_distinct_list_and_longest_run(self):
        self.assertEqual(self.vcd, ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'Optional', 'Path', 'REQUIRED_COLUMNS', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'Thresholds', 'TypeError', 'UnicodeDecodeError', 'ValueError', '_parse_finite', '_runs', '_write_fixture', 'abs', 'action', 'add_argument', 'all', 'any', 'append', 'argparse', 'args', 'argv', 'asdict', 'beside_script', 'breach', 'burst', 'burst_rows', 'check', 'checks', 'cl', 'classify', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'csv', 'current', 'dataclass', 'default', 'default_factory', 'deltas', 'description', 'dict', 'directory', 'dumps', 'encoding', 'entry', 'events', 'exc', 'exists', 'field', 'fieldnames', 'final_outside_box', 'flag', 'flags', 'float', 'frozen', 'frozen_rows', 'handle', 'help', 'indent', 'index', 'int', 'isfinite', 'isinstance', 'json', 'kwargs', 'lengths', 'list', 'loads', 'math', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'outcome', 'parent', 'parse_args', 'parse_seeds', 'parser', 'part', 'path', 'payload', 'previous', 'print', 'property', 'range', 'read_text', 'render_text', 'resolve', 'result', 'results', 'results_dir', 'row_number', 'rows', 'saturated_rows', 'saturation_bursts', 'saturation_pct', 'saturation_runs', 'seeds', 'self', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'str', 'strip', 'sys', 'tempfile', 'thresholds', 'tmp', 'torque_cap', 'triage', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'type', 'unsorted', 'verdict', 'warn_only', 'write_text'])
        self.assertEqual(
            max((_maxrun(x) for x in self.ids), default=0), 5)
        self.assertEqual(
            [x for x in self.vcd if _maxrun(x) == 5],
            ['lengths'],
        )

    def test_max_consonant_run_distribution(self):
        pp = collections.Counter(_maxrun(x) for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 15, 1: 283, 2: 550, 3: 199, 4: 12, 5: 4})
        self.assertEqual(
            dict(sorted(collections.Counter(
                _maxrun(x) for x in self.distinct).items())),
            {0: 2, 1: 51, 2: 103, 3: 48, 4: 2, 5: 1},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [],
        )

    def test_cluster_string_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.ids for c in _clusters(x)).items())),
            {'CL': 6, 'CT': 3, 'FR': 2, 'JS': 1, 'LT': 18, 'MM': 6, 'MNS': 7, 'ND': 1, 'PCT': 3, 'RN': 3, 'RQ': 6, 'RST': 3, 'ST': 3, 'Thr': 7, 'Typ': 1, 'WS': 3, 'bj': 1, 'br': 17, 'bs': 1, 'ch': 37, 'ck': 21, 'cks': 6, 'cl': 53, 'cs': 1, 'csv': 2, 'ct': 32, 'ctR': 1, 'dTr': 9, 'dd': 10, 'ds': 7, 'fl': 24, 'fr': 16, 'fy': 2, 'gs': 2, 'js': 7, 'kw': 2, 'ld': 1, 'ldn': 4, 'lds': 31, 'lf': 17, 'll': 1, 'lp': 4, 'lt': 26, 'lts': 15, 'lv': 1, 'mb': 7, 'mm': 17, 'mn': 3, 'mp': 1, 'mpf': 1, 'mps': 2, 'nc': 15, 'ncr': 4, 'nd': 20, 'ndl': 2, 'ng': 19, 'ngths': 4, 'nly': 4, 'ns': 10, 'nst': 5, 'nt': 56, 'ntP': 1, 'ntr': 2, 'ntry': 7, 'nts': 6, 'ny': 2, 'pct': 10, 'pl': 4, 'pp': 15, 'pr': 10, 'ps': 5, 'pt': 14, 'rd': 2, 'rg': 11, 'rgp': 1, 'rgs': 16, 'rgv': 2, 'rn': 15, 'rq': 6, 'rr': 33, 'rs': 21, 'rst': 12, 'rsts': 5, 'rt': 8, 'rty': 1, 'ry': 16, 'ryD': 1, 'scr': 4, 'sd': 1, 'sf': 2, 'sh': 31, 'spl': 2, 'ss': 24, 'st': 45, 'std': 1, 'str': 28, 'sts': 2, 'sys': 2, 'tc': 9, 'th': 30, 'thr': 24, 'tl': 1, 'tmp': 2, 'tr': 38, 'ts': 4, 'typ': 6, 'wl': 1, 'wr': 7, 'ws': 42, 'xc': 4, 'xt': 10, 'yl': 3},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.distinct for c in _clusters(x)).items())),
            {'CL': 2, 'CT': 1, 'FR': 1, 'JS': 1, 'LT': 6, 'MM': 2, 'MNS': 3, 'ND': 1, 'PCT': 1, 'RN': 1, 'RQ': 2, 'RST': 1, 'ST': 1, 'Thr': 1, 'Typ': 1, 'WS': 1, 'bj': 1, 'br': 3, 'bs': 1, 'ch': 5, 'ck': 2, 'cks': 1, 'cl': 11, 'cs': 1, 'csv': 1, 'ct': 9, 'ctR': 1, 'dTr': 1, 'dd': 1, 'ds': 3, 'fl': 3, 'fr': 3, 'fy': 1, 'gs': 1, 'js': 2, 'kw': 1, 'ld': 1, 'ldn': 1, 'lds': 2, 'lf': 2, 'll': 1, 'lp': 1, 'lt': 5, 'lts': 2, 'lv': 1, 'mb': 1, 'mm': 3, 'mn': 1, 'mp': 1, 'mpf': 1, 'mps': 1, 'nc': 3, 'ncr': 1, 'nd': 4, 'ndl': 1, 'ng': 5, 'ngths': 1, 'nly': 1, 'ns': 3, 'nst': 1, 'nt': 7, 'ntP': 1, 'ntr': 1, 'ntry': 1, 'nts': 2, 'ny': 1, 'pct': 2, 'pl': 1, 'pp': 1, 'pr': 3, 'ps': 1, 'pt': 4, 'rd': 1, 'rg': 2, 'rgp': 1, 'rgs': 4, 'rgv': 1, 'rn': 3, 'rq': 1, 'rr': 9, 'rs': 6, 'rst': 2, 'rsts': 1, 'rt': 3, 'rty': 1, 'ry': 3, 'ryD': 1, 'scr': 2, 'sd': 1, 'sf': 1, 'sh': 2, 'spl': 2, 'ss': 6, 'st': 10, 'std': 1, 'str': 2, 'sts': 1, 'sys': 1, 'tc': 1, 'th': 3, 'thr': 1, 'tl': 1, 'tmp': 1, 'tr': 4, 'ts': 1, 'typ': 1, 'wl': 1, 'wr': 2, 'ws': 8, 'xc': 2, 'xt': 4, 'yl': 1},
        )

    def test_no_documented_identifier_consonant_cluster_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-consonant-cluster" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
