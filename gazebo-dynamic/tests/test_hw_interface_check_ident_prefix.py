"""Identifier-prefix parity for hw_interface_check.py (Issue #4189, static, no sim).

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


def _prefix(identifier):
    return identifier.split("_", 1)[0]


class TestHwInterfaceCheckIdentPrefix(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = collections.Counter(_prefix(s) for s in cls.ids)
        cls.dist = collections.Counter(_prefix(s) for s in cls.distinct)

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)
        self.assertEqual(len(self.occ), 58)
        self.assertEqual(len(self.dist), 58)
        self.assertEqual(sum(self.occ.values()), 200)
        self.assertEqual(sum(self.dist.values()), 59)

    def test_full_prefix_distributions(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'': 4, 'EXPECTED': 2, 'PID': 2, 'Path': 4, 'REQUIRED': 2, 'append': 9, 'args': 4, 'argv': 4, 'bad': 2, 'check': 5, 'cols': 3, 'contract': 6, 'count': 1, 'dict': 1, 'dumps': 1, 'e': 2, 'ensure': 1, 'enumerate': 1, 'errors': 15, 'exists': 2, 'exit': 1, 'file': 1, 'float': 1, 'freeze': 3, 'get': 16, 'good': 4, 'i': 4, 'isfinite': 1, 'isinstance': 3, 'items': 3, 'json': 3, 'k': 2, 'key': 8, 'len': 1, 'limits': 7, 'list': 1, 'loads': 2, 'main': 2, 'math': 1, 'missing': 3, 'names': 2, 'parent': 6, 'path': 8, 'print': 4, 'range': 1, 'read': 2, 'resolve': 3, 's': 2, 'self': 2, 'sorted': 1, 'stderr': 1, 'suction': 4, 'sys': 3, 'text': 2, 'v': 7, 'walk': 4, 'want': 6, 'x': 4})
        self.assertEqual(dict(sorted(self.dist.items())), {'': 2, 'EXPECTED': 1, 'PID': 1, 'Path': 1, 'REQUIRED': 1, 'append': 1, 'args': 1, 'argv': 1, 'bad': 1, 'check': 1, 'cols': 1, 'contract': 1, 'count': 1, 'dict': 1, 'dumps': 1, 'e': 1, 'ensure': 1, 'enumerate': 1, 'errors': 1, 'exists': 1, 'exit': 1, 'file': 1, 'float': 1, 'freeze': 1, 'get': 1, 'good': 1, 'i': 1, 'isfinite': 1, 'isinstance': 1, 'items': 1, 'json': 1, 'k': 1, 'key': 1, 'len': 1, 'limits': 1, 'list': 1, 'loads': 1, 'main': 1, 'math': 1, 'missing': 1, 'names': 1, 'parent': 1, 'path': 1, 'print': 1, 'range': 1, 'read': 1, 'resolve': 1, 's': 1, 'self': 1, 'sorted': 1, 'stderr': 1, 'suction': 1, 'sys': 1, 'text': 1, 'v': 1, 'walk': 1, 'want': 1, 'x': 1})

    def test_max_and_top_prefixes(self):
        self.assertEqual(max(self.occ.values()), 16)
        self.assertEqual(
            sorted(k for k, v in self.occ.items() if v == max(self.occ.values())),
            ['get'],
        )
        self.assertEqual(
            sorted(self.occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)],
        )
        self.assertEqual(
            sorted(self.dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('', 2), ('EXPECTED', 1), ('PID', 1), ('Path', 1), ('REQUIRED', 1), ('append', 1), ('args', 1), ('argv', 1), ('bad', 1), ('check', 1)],
        )

    def test_no_underscore_empty_and_prefix_lengths(self):
        self.assertEqual(sum("_" not in s for s in self.ids), 189)
        self.assertEqual(
            sum("_" not in s for s in self.distinct), 53
        )
        self.assertEqual(sum(_prefix(s) == "" for s in self.ids), 4)
        lengths = collections.Counter(len(_prefix(s)) for s in self.ids)
        self.assertEqual(dict(sorted(lengths.items())), {0: 4, 1: 21, 3: 32, 4: 53, 5: 20, 6: 45, 7: 10, 8: 11, 9: 1, 10: 3})
        self.assertEqual(
            [i for i in range(max(lengths) + 1) if i not in lengths],
            [2],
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
