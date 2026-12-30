"""Identifier-hapax parity for log_triage.py (Issue #4431, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifiers collected from Name.id, arg.arg, FunctionDef/AsyncFunctionDef/
ClassDef.name, Attribute.attr, keyword.arg (skip None), distinct
case-sensitively. Hapax = distinct identifier with frequency exactly 1;
dis = frequency exactly 2; repeated = frequency at least 2.
Code-only divergence pinned: no identifier-hapax anchors in repo Markdown.
"""
import ast
import collections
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


class TestLogTriageIdentHapax(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        hapax = [s for s in self.distinct if self.freq[s] == 1]
        self.assertEqual(len(hapax), 38)
        self.assertEqual(sum(self.freq[s] for s in hapax), 38)
        self.assertEqual(len(self.ids) - len(hapax), 1025)

    def test_hapax_and_dis_lists(self):
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == 1),
            ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'],
        )
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == 2),
            ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'],
        )
        self.assertEqual(
            sum(1 for s in self.distinct if self.freq[s] == 2),
            40,
        )

    def test_repeated_and_maximum(self):
        repeated = [s for s in self.distinct if self.freq[s] >= 2]
        self.assertEqual(len(repeated), 169)
        self.assertEqual(
            sum(self.freq[s] for s in repeated), 1025
        )
        maxf = max(self.freq.values())
        self.assertEqual(maxf, 35)
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == maxf),
            ['r'],
        )

    def test_frequency_of_frequencies(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.freq.values()).items())),
            {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1},
        )

    def test_no_documented_identifier_hapax_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-hapax" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
