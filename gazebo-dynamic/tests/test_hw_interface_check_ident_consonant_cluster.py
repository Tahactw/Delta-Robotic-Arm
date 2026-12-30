"""Identifier-consonant-cluster parity for hw_interface_check.py (Issue #4369, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"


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


class TestHwInterfaceCheckIdentConsonantCluster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.vc = [s for s in cls.ids if _clusters(s)]
        cls.vcd = sorted(set(cls.vc))

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)
        self.assertEqual(len(self.vc), 135)
        self.assertEqual(len(self.vcd), 40)
        self.assertEqual(len(self.ids) - len(self.vc), 65)
        self.assertEqual(
            sum(len(_clusters(x)) for x in self.ids), 188)

    def test_distinct_list_and_longest_run(self):
        self.assertEqual(self.vcd, ['EXPECTED', 'Path', 'REQUIRED_SIGNALS', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'count', 'dict', 'dumps', 'ensure_ascii', 'errors', 'exists', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'limits', 'list', 'loads', 'math', 'missing', 'parent', 'path', 'print', 'range', 'read_text', 'resolve', 'self_test', 'sorted', 'stderr', 'suction', 'sys', 'text', 'walk', 'want'])
        self.assertEqual(
            max((_maxrun(x) for x in self.ids), default=0), 3)
        self.assertEqual(
            [x for x in self.vcd if _maxrun(x) == 3],
            ['args', 'argv', 'contract', 'dumps', 'exists', 'isinstance', 'stderr', 'sys'],
        )

    def test_max_consonant_run_distribution(self):
        pp = collections.Counter(_maxrun(x) for x in self.ids)
        self.assertEqual(dict(sorted(pp.items())), {0: 6, 1: 59, 2: 111, 3: 24})
        self.assertEqual(
            dict(sorted(collections.Counter(
                _maxrun(x) for x in self.distinct).items())),
            {0: 2, 1: 17, 2: 32, 3: 8},
        )
        self.assertEqual(
            [i for i in range(0, max(pp) + 1) if i not in pp],
            [],
        )

    def test_cluster_string_distribution(self):
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.ids for c in _clusters(x)).items())),
            {'CT': 2, 'GN': 2, 'LS': 2, 'XP': 2, 'ch': 5, 'ck': 5, 'ct': 11, 'ds': 2, 'fl': 1, 'fr': 3, 'js': 3, 'lf': 2, 'lk': 4, 'ls': 3, 'lv': 3, 'mps': 1, 'ms': 3, 'nc': 3, 'nd': 9, 'ng': 4, 'ns': 1, 'nst': 3, 'nt': 17, 'ntr': 6, 'pp': 9, 'pr': 4, 'rgs': 4, 'rgv': 4, 'rr': 16, 'rs': 15, 'rt': 1, 'sc': 1, 'sf': 1, 'ss': 3, 'st': 3, 'std': 1, 'sts': 2, 'sys': 3, 'th': 13, 'ts': 7, 'xt': 4},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(
                c for x in self.distinct for c in _clusters(x)).items())),
            {'CT': 1, 'GN': 1, 'LS': 1, 'XP': 1, 'ch': 1, 'ck': 1, 'ct': 3, 'ds': 1, 'fl': 1, 'fr': 1, 'js': 1, 'lf': 1, 'lk': 1, 'ls': 1, 'lv': 1, 'mps': 1, 'ms': 1, 'nc': 1, 'nd': 1, 'ng': 2, 'ns': 1, 'nst': 1, 'nt': 4, 'ntr': 1, 'pp': 1, 'pr': 1, 'rgs': 1, 'rgv': 1, 'rr': 2, 'rs': 1, 'rt': 1, 'sc': 1, 'sf': 1, 'ss': 1, 'st': 2, 'std': 1, 'sts': 1, 'sys': 1, 'th': 3, 'ts': 1, 'xt': 2},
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
