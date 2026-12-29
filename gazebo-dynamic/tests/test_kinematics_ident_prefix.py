"""Identifier-prefix parity for kinematics.py (Issue #4190, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"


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


class TestKinematicsIdentPrefix(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = collections.Counter(_prefix(s) for s in cls.ids)
        cls.dist = collections.Counter(_prefix(s) for s in cls.distinct)

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)
        self.assertEqual(len(self.occ), 58)
        self.assertEqual(len(self.dist), 58)
        self.assertEqual(sum(self.occ.values()), 201)
        self.assertEqual(sum(self.dist.values()), 58)

    def test_full_prefix_distributions(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'': 1, 'A': 4, 'L1': 4, 'L2': 3, 'L2e': 2, 'PHIS': 3, 'Rb': 2, 'Rp': 3, 'S': 3, 'ValueError': 5, 'ZB': 2, 'a': 3, 'abs': 1, 'all': 2, 'append': 2, 'arctan2': 1, 'array': 9, 'asarray': 1, 'b': 3, 'base': 3, 'c': 3, 'cands': 2, 'cos': 3, 'd': 4, 'deg2rad': 1, 'dt': 3, 'du': 5, 'dz': 5, 'e': 4, 'elbows': 3, 'enumerate': 1, 'float': 1, 'h': 2, 'h2': 5, 'i': 3, 'ik': 2, 'isfinite': 2, 'key': 1, 'linalg': 1, 'max': 3, 'negb': 2, 'norm': 1, 'np': 26, 'p': 15, 'perp': 3, 'phi': 8, 'print': 2, 'q': 2, 'qs': 6, 'r2': 5, 'rad2deg': 1, 'round': 2, 'shape': 1, 'sin': 3, 'sqrt': 2, 't': 2, 'u': 7, 'v': 2})
        self.assertEqual(dict(sorted(self.dist.items())), {'': 1, 'A': 1, 'L1': 1, 'L2': 1, 'L2e': 1, 'PHIS': 1, 'Rb': 1, 'Rp': 1, 'S': 1, 'ValueError': 1, 'ZB': 1, 'a': 1, 'abs': 1, 'all': 1, 'append': 1, 'arctan2': 1, 'array': 1, 'asarray': 1, 'b': 1, 'base': 1, 'c': 1, 'cands': 1, 'cos': 1, 'd': 1, 'deg2rad': 1, 'dt': 1, 'du': 1, 'dz': 1, 'e': 1, 'elbows': 1, 'enumerate': 1, 'float': 1, 'h': 1, 'h2': 1, 'i': 1, 'ik': 1, 'isfinite': 1, 'key': 1, 'linalg': 1, 'max': 1, 'negb': 1, 'norm': 1, 'np': 1, 'p': 1, 'perp': 1, 'phi': 1, 'print': 1, 'q': 1, 'qs': 1, 'r2': 1, 'rad2deg': 1, 'round': 1, 'shape': 1, 'sin': 1, 'sqrt': 1, 't': 1, 'u': 1, 'v': 1})

    def test_max_and_top_prefixes(self):
        self.assertEqual(max(self.occ.values()), 26)
        self.assertEqual(
            sorted(k for k, v in self.occ.items() if v == max(self.occ.values())),
            ['np'],
        )
        self.assertEqual(
            sorted(self.occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)],
        )
        self.assertEqual(
            sorted(self.dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('', 1), ('A', 1), ('L1', 1), ('L2', 1), ('L2e', 1), ('PHIS', 1), ('Rb', 1), ('Rp', 1), ('S', 1), ('ValueError', 1)],
        )

    def test_no_underscore_empty_and_prefix_lengths(self):
        self.assertEqual(sum("_" not in s for s in self.ids), 200)
        self.assertEqual(
            sum("_" not in s for s in self.distinct), 57
        )
        self.assertEqual(sum(_prefix(s) == "" for s in self.ids), 1)
        lengths = collections.Counter(len(_prefix(s)) for s in self.ids)
        self.assertEqual(dict(sorted(lengths.items())), {0: 1, 1: 57, 2: 71, 3: 23, 4: 14, 5: 17, 6: 6, 7: 4, 8: 2, 9: 1, 10: 5})
        self.assertEqual(
            [i for i in range(max(lengths) + 1) if i not in lengths],
            [],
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
