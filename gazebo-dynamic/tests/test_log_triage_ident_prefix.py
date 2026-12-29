"""Identifier-prefix parity for log_triage.py (Issue #4191, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifier-prefix = segment before the first "_" (whole identifier if no
"_"), as-is case. Code-only divergence pinned: no identifier-prefix
anchors in repo Markdown.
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


def _prefix(identifier):
    return identifier.split("_", 1)[0]


class TestLogTriageIdentPrefix(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = collections.Counter(_prefix(s) for s in cls.ids)
        cls.dist = collections.Counter(_prefix(s) for s in cls.distinct)

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.occ), 168)
        self.assertEqual(len(self.dist), 168)
        self.assertEqual(sum(self.occ.values()), 1063)
        self.assertEqual(sum(self.dist.values()), 207)

    def test_full_prefix_distributions(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'': 15, 'ArgumentParser': 1, 'DEFAULT': 18, 'DataError': 16, 'DictReader': 1, 'Error': 1, 'Exception': 1, 'FROZEN': 2, 'JSONDecodeError': 1, 'OSError': 2, 'Optional': 9, 'Path': 9, 'REQUIRED': 2, 'SeedTriage': 9, 'Sequence': 6, 'TORQUE': 3, 'TemporaryDirectory': 1, 'Thresholds': 7, 'TypeError': 1, 'UnicodeDecodeError': 2, 'ValueError': 2, 'a': 2, 'abs': 1, 'action': 2, 'add': 10, 'all': 1, 'anomalies': 22, 'any': 2, 'append': 15, 'argparse': 1, 'args': 12, 'argv': 2, 'asdict': 1, 'b': 2, 'bad': 3, 'beside': 3, 'bool': 5, 'breach': 8, 'burst': 12, 'c': 13, 'check': 14, 'checks': 6, 'cl': 2, 'classify': 2, 'clean': 3, 'closure': 44, 'column': 3, 'csv': 2, 'cubes': 7, 'current': 7, 'd': 7, 'dataclass': 2, 'default': 9, 'deltas': 4, 'description': 1, 'detail': 4, 'dict': 4, 'directory': 14, 'dumps': 2, 'encoding': 4, 'entry': 7, 'enumerate': 2, 'events': 3, 'exc': 3, 'exists': 2, 'exit': 1, 'failed': 3, 'field': 1, 'fieldnames': 4, 'file': 1, 'final': 7, 'flag': 2, 'flags': 2, 'float': 20, 'frozen': 11, 'gap': 2, 'get': 10, 'handle': 2, 'help': 4, 'i': 13, 'indent': 1, 'index': 2, 'int': 29, 'is': 1, 'isfinite': 2, 'isinstance': 5, 'isolated': 5, 'join': 6, 'json': 5, 'key': 4, 'kwargs': 2, 'len': 9, 'lengths': 4, 'lines': 8, 'list': 12, 'loads': 1, 'main': 7, 'map': 1, 'math': 2, 'max': 11, 'median': 1, 'missed': 14, 'missing': 6, 'name': 6, 'nargs': 1, 'newline': 1, 'object': 1, 'ok': 5, 'open': 1, 'outcome': 9, 'parent': 2, 'parse': 3, 'parser': 12, 'part': 3, 'path': 19, 'payload': 3, 'pose': 5, 'positive': 3, 'previous': 4, 'print': 5, 'property': 1, 'r': 35, 'range': 5, 'raw': 7, 'read': 1, 'reader': 3, 'render': 2, 'resolve': 1, 'result': 11, 'results': 15, 'row': 14, 'rows': 9, 'saturated': 9, 'saturation': 18, 'seed': 14, 'seeds': 4, 'self': 17, 'sorted': 2, 'split': 1, 'splitlines': 1, 'stale': 28, 'statistics': 1, 'stderr': 1, 'str': 26, 'strip': 2, 'sum': 7, 'sys': 2, 't': 2, 'tau': 2, 'taus': 7, 'tempfile': 1, 'thresholds': 24, 'times': 10, 'tmp': 2, 'torque': 6, 'triage': 38, 'tuple': 4, 'type': 6, 'unsorted': 3, 'v': 4, 'validate': 2, 'value': 7, 'values': 1, 'verdict': 2, 'verified': 9, 'warn': 4, 'write': 2, 'zip': 2})
        self.assertEqual(dict(sorted(self.dist.items())), {'': 6, 'ArgumentParser': 1, 'DEFAULT': 6, 'DataError': 1, 'DictReader': 1, 'Error': 1, 'Exception': 1, 'FROZEN': 1, 'JSONDecodeError': 1, 'OSError': 1, 'Optional': 1, 'Path': 1, 'REQUIRED': 1, 'SeedTriage': 1, 'Sequence': 1, 'TORQUE': 1, 'TemporaryDirectory': 1, 'Thresholds': 1, 'TypeError': 1, 'UnicodeDecodeError': 1, 'ValueError': 1, 'a': 1, 'abs': 1, 'action': 1, 'add': 1, 'all': 1, 'anomalies': 1, 'any': 1, 'append': 1, 'argparse': 1, 'args': 1, 'argv': 1, 'asdict': 1, 'b': 1, 'bad': 1, 'beside': 1, 'bool': 1, 'breach': 1, 'burst': 2, 'c': 1, 'check': 1, 'checks': 1, 'cl': 1, 'classify': 1, 'clean': 1, 'closure': 7, 'column': 1, 'csv': 1, 'cubes': 1, 'current': 1, 'd': 1, 'dataclass': 1, 'default': 2, 'deltas': 1, 'description': 1, 'detail': 1, 'dict': 1, 'directory': 1, 'dumps': 1, 'encoding': 1, 'entry': 1, 'enumerate': 1, 'events': 1, 'exc': 1, 'exists': 1, 'exit': 1, 'failed': 1, 'field': 1, 'fieldnames': 1, 'file': 1, 'final': 2, 'flag': 1, 'flags': 1, 'float': 1, 'frozen': 2, 'gap': 1, 'get': 1, 'handle': 1, 'help': 1, 'i': 1, 'indent': 1, 'index': 1, 'int': 1, 'is': 1, 'isfinite': 1, 'isinstance': 1, 'isolated': 1, 'join': 1, 'json': 1, 'key': 1, 'kwargs': 1, 'len': 1, 'lengths': 1, 'lines': 1, 'list': 1, 'loads': 1, 'main': 1, 'map': 1, 'math': 1, 'max': 2, 'median': 1, 'missed': 2, 'missing': 2, 'name': 1, 'nargs': 1, 'newline': 1, 'object': 1, 'ok': 1, 'open': 1, 'outcome': 1, 'parent': 1, 'parse': 2, 'parser': 1, 'part': 1, 'path': 1, 'payload': 1, 'pose': 1, 'positive': 1, 'previous': 1, 'print': 1, 'property': 1, 'r': 1, 'range': 1, 'raw': 1, 'read': 1, 'reader': 1, 'render': 1, 'resolve': 1, 'result': 1, 'results': 2, 'row': 2, 'rows': 1, 'saturated': 2, 'saturation': 4, 'seed': 1, 'seeds': 1, 'self': 2, 'sorted': 1, 'split': 1, 'splitlines': 1, 'stale': 6, 'statistics': 1, 'stderr': 1, 'str': 1, 'strip': 1, 'sum': 1, 'sys': 1, 't': 1, 'tau': 1, 'taus': 1, 'tempfile': 1, 'thresholds': 1, 'times': 1, 'tmp': 1, 'torque': 1, 'triage': 4, 'tuple': 1, 'type': 1, 'unsorted': 1, 'v': 1, 'validate': 1, 'value': 1, 'values': 1, 'verdict': 1, 'verified': 1, 'warn': 1, 'write': 1, 'zip': 1})

    def test_max_and_top_prefixes(self):
        self.assertEqual(max(self.occ.values()), 44)
        self.assertEqual(
            sorted(k for k, v in self.occ.items() if v == max(self.occ.values())),
            ['closure'],
        )
        self.assertEqual(
            sorted(self.occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('closure', 44), ('triage', 38), ('r', 35), ('int', 29), ('stale', 28), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19)],
        )
        self.assertEqual(
            sorted(self.dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('closure', 7), ('', 6), ('DEFAULT', 6), ('stale', 6), ('saturation', 4), ('triage', 4), ('burst', 2), ('default', 2), ('final', 2), ('frozen', 2)],
        )

    def test_no_underscore_empty_and_prefix_lengths(self):
        self.assertEqual(sum("_" not in s for s in self.ids), 854)
        self.assertEqual(
            sum("_" not in s for s in self.distinct), 151
        )
        self.assertEqual(sum(_prefix(s) == "" for s in self.ids), 15)
        lengths = collections.Counter(len(_prefix(s)) for s in self.ids)
        self.assertEqual(dict(sorted(lengths.items())), {0: 15, 1: 78, 2: 8, 3: 150, 4: 164, 5: 159, 6: 169, 7: 121, 8: 54, 9: 67, 10: 72, 11: 1, 14: 1, 15: 1, 18: 3})
        self.assertEqual(
            [i for i in range(max(lengths) + 1) if i not in lengths],
            [12, 13, 16, 17],
        )

    def test_no_documented_identifier_prefix_anchors(self):
        hits = []
        for path in ROOT.rglob("*.md"):
            if ".git" in path.parts:
                continue
            if "identifier-prefix" in path.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
