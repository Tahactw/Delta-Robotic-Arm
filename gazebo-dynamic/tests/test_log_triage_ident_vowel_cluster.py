"""Identifier-vowel-cluster parity for log_triage.py (Issue #4341, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Vowels are exactly aeiouAEIOU (y is not a vowel). A vowel cluster is a
maximal contiguous run of vowels with length >= 2; a vowel-cluster
identifier contains at least one such cluster (cluster strings as-is case).
Code-only divergence pinned: no identifier-vowel-cluster anchors in repo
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
    return re.findall(r"[aeiouAEIOU]+", s)


def _clusters(s):
    return [r for r in _runs(s) if len(r) >= 2]


def _maxrun(s):
    return max((len(r) for r in _runs(s)), default=0)


class TestLogTriageIdentVowelCluster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.vc = [s for s in cls.ids if _clusters(s)]
        cls.vcd = sorted(set(cls.vc))

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.vc), 328)
        self.assertEqual(len(self.vcd), 64)
        self.assertEqual(len(self.ids) - len(self.vc), 735)
        self.assertEqual(
            sum(len(_clusters(x)) for x in self.ids), 349)

    def test_distinct_list_and_longest_run(self):
        self.assertEqual(self.vcd, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'DictReader', 'Exception', 'JSONDecodeError', 'Optional', 'REQUIRED_COLUMNS', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'TypeError', 'UnicodeDecodeError', 'ValueError', 'action', 'anomalies', 'bool', 'breach', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'default', 'default_factory', 'description', 'detail', 'failed', 'field', 'fieldnames', 'final_outside_box', 'float', 'join', 'loads', 'main', 'max_saturation_pct', 'median', 'outcome', 'parse_seeds', 'payload', 'previous', 'read_text', 'reader', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'sorted_count', 'stale_nonincreasing_t', 'tau', 'taus', 'torque_cap', 'triage', 'triage_control_log', 'triage_result_json', 'triage_seed', 'value', 'values', 'verified'])
        self.assertEqual(
            max((_maxrun(x) for x in self.ids), default=0), 3)
        self.assertEqual(
            [x for x in self.vcd if _maxrun(x) == 3],
            ['ValueError', 'previous'],
        )

    def test_max_vowel_run_distribution(self):
        pp = collections.Counter(_maxrun(x) for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 97, 1: 638, 2: 322, 3: 6})
        self.assertEqual(
            dict(sorted(collections.Counter(
                _maxrun(x) for x in self.distinct).items())),
            {0: 11, 1: 132, 2: 62, 3: 2},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [],
        )

    def test_cluster_string_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.ids for c in _clusters(x)).items())),
            {'AI': 3, 'AU': 18, 'IO': 3, 'UE': 6, 'UI': 2, 'aE': 16, 'ai': 21, 'au': 18, 'eE': 4, 'ea': 29, 'ee': 32, 'ia': 48, 'ie': 36, 'io': 37, 'iou': 4, 'oa': 24, 'oi': 6, 'oo': 5, 'ou': 15, 'ue': 20, 'ueE': 2},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.distinct for c in _clusters(x)).items())),
            {'AI': 1, 'AU': 6, 'IO': 1, 'UE': 2, 'UI': 1, 'aE': 1, 'ai': 4, 'au': 4, 'eE': 3, 'ea': 8, 'ee': 5, 'ia': 6, 'ie': 4, 'io': 9, 'iou': 1, 'oa': 3, 'oi': 1, 'oo': 1, 'ou': 3, 'ue': 4, 'ueE': 1},
        )

    def test_no_documented_identifier_vowel_cluster_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-vowel-cluster" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
