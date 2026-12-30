"""Identifier-suffix parity for log_triage.py (Issue #4221, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifier-suffix = segment after the last "_" (whole identifier if no
"_"), as-is case. Code-only divergence pinned: no identifier-suffix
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


def _suffix(identifier):
    return identifier.rsplit("_", 1)[-1]


class TestLogTriageIdentSuffix(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = collections.Counter(_suffix(s) for s in cls.ids)
        cls.dist = collections.Counter(_suffix(s) for s in cls.distinct)

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.occ), 182)
        self.assertEqual(len(self.dist), 182)
        self.assertEqual(sum(self.occ.values()), 1063)
        self.assertEqual(sum(self.dist.values()), 207)

    def test_full_suffix_distributions(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'': 3, 'ArgumentParser': 1, 'CAP': 3, 'COLUMNS': 7, 'DataError': 16, 'DictReader': 1, 'Error': 1, 'Exception': 1, 'FACTOR': 3, 'JSONDecodeError': 1, 'MM': 6, 'OSError': 2, 'Optional': 9, 'PCT': 3, 'Path': 9, 'ROWS': 3, 'SeedTriage': 9, 'Sequence': 6, 'TemporaryDirectory': 1, 'Thresholds': 7, 'TypeError': 1, 'UnicodeDecodeError': 2, 'ValueError': 2, 'a': 2, 'abs': 1, 'action': 2, 'all': 1, 'anomalies': 22, 'any': 2, 'append': 15, 'argparse': 1, 'args': 13, 'argument': 10, 'argv': 2, 'asdict': 1, 'b': 2, 'bad': 3, 'bool': 5, 'box': 4, 'breach': 8, 'burst': 5, 'bursts': 5, 'c': 13, 'cap': 6, 'check': 14, 'checks': 6, 'cl': 2, 'classify': 2, 'clean': 3, 'closure': 14, 'column': 3, 'count': 2, 'csv': 2, 'cubes': 7, 'current': 7, 'd': 7, 'dataclass': 2, 'default': 8, 'deltas': 4, 'description': 1, 'detail': 4, 'dict': 4, 'dir': 9, 'directory': 14, 'dumps': 2, 'encoding': 4, 'entry': 7, 'enumerate': 2, 'episodes': 4, 'events': 6, 'exc': 3, 'exists': 2, 'exit': 1, 'factor': 6, 'factory': 1, 'failed': 3, 'field': 1, 'fieldnames': 4, 'file': 1, 'final': 3, 'finite': 4, 'fixture': 5, 'flag': 2, 'flags': 2, 'float': 20, 'frozen': 8, 'gaps': 5, 'get': 10, 'handle': 2, 'help': 4, 'i': 13, 'indent': 1, 'index': 2, 'int': 29, 'isfinite': 2, 'isinstance': 5, 'isolated': 5, 'join': 6, 'json': 7, 'key': 4, 'kwargs': 2, 'len': 9, 'lengths': 4, 'limit': 2, 'lines': 8, 'list': 12, 'loads': 1, 'log': 2, 'main': 7, 'map': 1, 'math': 2, 'max': 5, 'median': 1, 'missed': 7, 'missing': 3, 'mm': 17, 'name': 6, 'nargs': 1, 'newline': 1, 'number': 7, 'object': 1, 'ok': 5, 'only': 4, 'open': 1, 'outcome': 9, 'parent': 2, 'parser': 12, 'part': 3, 'path': 19, 'payload': 3, 'pct': 10, 'pick': 7, 'pose': 5, 'positive': 3, 'previous': 4, 'print': 5, 'property': 1, 'r': 35, 'range': 5, 'raw': 7, 'reader': 3, 'resolve': 1, 'result': 11, 'results': 7, 'row': 7, 'rows': 42, 'run': 5, 'runs': 7, 'saturated': 4, 'script': 3, 'seed': 17, 'seeds': 6, 'self': 14, 'split': 1, 'splitlines': 1, 'stale': 4, 'statistics': 1, 'stderr': 1, 'str': 26, 'strip': 2, 'sum': 7, 'sys': 2, 't': 6, 'tau': 2, 'taus': 7, 'tempfile': 1, 'test': 3, 'text': 5, 'thresholds': 24, 'times': 10, 'tmp': 2, 'triage': 31, 'tuple': 4, 'type': 6, 'unsorted': 3, 'v': 4, 'validate': 2, 'value': 7, 'values': 1, 'verdict': 2, 'verified': 9, 'zip': 2})
        self.assertEqual(dict(sorted(self.dist.items())), {'': 3, 'ArgumentParser': 1, 'CAP': 1, 'COLUMNS': 3, 'DataError': 1, 'DictReader': 1, 'Error': 1, 'Exception': 1, 'FACTOR': 1, 'JSONDecodeError': 1, 'MM': 2, 'OSError': 1, 'Optional': 1, 'PCT': 1, 'Path': 1, 'ROWS': 1, 'SeedTriage': 1, 'Sequence': 1, 'TemporaryDirectory': 1, 'Thresholds': 1, 'TypeError': 1, 'UnicodeDecodeError': 1, 'ValueError': 1, 'a': 1, 'abs': 1, 'action': 1, 'all': 1, 'anomalies': 1, 'any': 1, 'append': 1, 'argparse': 1, 'args': 2, 'argument': 1, 'argv': 1, 'asdict': 1, 'b': 1, 'bad': 1, 'bool': 1, 'box': 1, 'breach': 1, 'burst': 1, 'bursts': 1, 'c': 1, 'cap': 1, 'check': 1, 'checks': 1, 'cl': 1, 'classify': 1, 'clean': 1, 'closure': 1, 'column': 1, 'count': 1, 'csv': 1, 'cubes': 1, 'current': 1, 'd': 1, 'dataclass': 1, 'default': 1, 'deltas': 1, 'description': 1, 'detail': 1, 'dict': 1, 'dir': 2, 'directory': 1, 'dumps': 1, 'encoding': 1, 'entry': 1, 'enumerate': 1, 'episodes': 1, 'events': 2, 'exc': 1, 'exists': 1, 'exit': 1, 'factor': 1, 'factory': 1, 'failed': 1, 'field': 1, 'fieldnames': 1, 'file': 1, 'final': 1, 'finite': 1, 'fixture': 1, 'flag': 1, 'flags': 1, 'float': 1, 'frozen': 1, 'gaps': 1, 'get': 1, 'handle': 1, 'help': 1, 'i': 1, 'indent': 1, 'index': 1, 'int': 1, 'isfinite': 1, 'isinstance': 1, 'isolated': 1, 'join': 1, 'json': 2, 'key': 1, 'kwargs': 1, 'len': 1, 'lengths': 1, 'limit': 1, 'lines': 1, 'list': 1, 'loads': 1, 'log': 1, 'main': 1, 'map': 1, 'math': 1, 'max': 1, 'median': 1, 'missed': 1, 'missing': 1, 'mm': 3, 'name': 1, 'nargs': 1, 'newline': 1, 'number': 1, 'object': 1, 'ok': 1, 'only': 1, 'open': 1, 'outcome': 1, 'parent': 1, 'parser': 1, 'part': 1, 'path': 1, 'payload': 1, 'pct': 2, 'pick': 1, 'pose': 1, 'positive': 1, 'previous': 1, 'print': 1, 'property': 1, 'r': 1, 'range': 1, 'raw': 1, 'reader': 1, 'resolve': 1, 'result': 1, 'results': 1, 'row': 1, 'rows': 8, 'run': 1, 'runs': 2, 'saturated': 1, 'script': 1, 'seed': 2, 'seeds': 2, 'self': 1, 'split': 1, 'splitlines': 1, 'stale': 1, 'statistics': 1, 'stderr': 1, 'str': 1, 'strip': 1, 'sum': 1, 'sys': 1, 't': 2, 'tau': 1, 'taus': 1, 'tempfile': 1, 'test': 1, 'text': 3, 'thresholds': 1, 'times': 1, 'tmp': 1, 'triage': 1, 'tuple': 1, 'type': 1, 'unsorted': 1, 'v': 1, 'validate': 1, 'value': 1, 'values': 1, 'verdict': 1, 'verified': 1, 'zip': 1})

    def test_max_and_top_suffixes(self):
        self.assertEqual(max(self.occ.values()), 42)
        self.assertEqual(
            sorted(k for k, v in self.occ.items() if v == max(self.occ.values())),
            ['rows'],
        )
        self.assertEqual(
            sorted(self.occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('rows', 42), ('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('mm', 17)],
        )
        self.assertEqual(
            sorted(self.dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('rows', 8), ('', 3), ('COLUMNS', 3), ('mm', 3), ('text', 3), ('MM', 2), ('args', 2), ('dir', 2), ('events', 2), ('json', 2)],
        )

    def test_no_underscore_empty_and_suffix_lengths(self):
        self.assertEqual(sum("_" not in s for s in self.ids), 854)
        self.assertEqual(
            sum("_" not in s for s in self.distinct), 151
        )
        self.assertEqual(sum(_suffix(s) == "" for s in self.ids), 3)
        lengths = collections.Counter(len(_suffix(s)) for s in self.ids)
        self.assertEqual(dict(sorted(lengths.items())), {0: 3, 1: 82, 2: 30, 3: 167, 4: 229, 5: 125, 6: 165, 7: 74, 8: 66, 9: 62, 10: 54, 11: 1, 14: 1, 15: 1, 18: 3})
        self.assertEqual(
            [i for i in range(max(lengths) + 1) if i not in lengths],
            [12, 13, 16, 17],
        )

    def test_no_documented_identifier_suffix_anchors(self):
        hits = []
        for path in ROOT.rglob("*.md"):
            if ".git" in path.parts:
                continue
            if "identifier-suffix" in path.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
