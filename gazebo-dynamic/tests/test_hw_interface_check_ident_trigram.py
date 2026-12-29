"""Identifier-trigram parity for hw_interface_check.py (Issue #4159, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Code-only divergence pinned: no identifier-trigram anchors in repo Markdown.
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
    return out


def _trigrams(identifier):
    return [identifier[i:i + 3] for i in range(len(identifier) - 2)]


class TestHwInterfaceCheckIdentTrigram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [t for s in cls.ids for t in _trigrams(s)]
        cls.dist = [t for s in cls.distinct for t in _trigrams(s)]

    def test_totals(self):
        self.assertEqual(len(self.ids), 198)
        self.assertEqual(len(self.distinct), 57)
        self.assertEqual(len(self.occ), 579)
        self.assertEqual(len(self.dist), 183)
        self.assertEqual(len(set(self.occ)), 168)
        self.assertEqual(len(set(self.dist)), 168)

    def test_per_identifier_distributions(self):
        self.assertEqual(
            dict(sorted(collections.Counter(len(_trigrams(s)) for s in self.ids).items())),
            {0: 21, 1: 32, 2: 48, 3: 20, 4: 44, 5: 10, 6: 13, 7: 5, 8: 3, 14: 2},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(len(_trigrams(s)) for s in self.distinct).items())),
            {0: 6, 1: 6, 2: 15, 3: 9, 4: 8, 5: 3, 6: 5, 7: 3, 8: 1, 14: 1},
        )

    def test_max_and_top_trigrams(self):
        occ = collections.Counter(self.occ)
        dist = collections.Counter(self.dist)
        self.assertEqual(max(occ.values()), 16)
        self.assertEqual(max(dist.values()), 3)
        self.assertEqual(sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('err', 16), ('get', 16), ('ors', 15), ('ror', 15), ('rro', 15), ('ath', 13), ('app', 9), ('end', 9), ('pen', 9), ('ppe', 9)])
        self.assertEqual(sorted(dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('ath', 3), ('_te', 2), ('ame', 2), ('arg', 2), ('e__', 2), ('err', 2), ('exi', 2), ('ext', 2), ('ist', 2), ('ite', 2)])

    def test_no_trigram_absent_and_longest(self):
        self.assertEqual(sum(len(s) < 3 for s in self.ids), 21)
        self.assertEqual(sum(len(s) < 3 for s in self.distinct), 6)
        self.assertEqual(sorted({s for s in self.ids if len(s) < 3}), ['e', 'i', 'k', 's', 'v', 'x'])
        per = collections.Counter(len(_trigrams(s)) for s in self.ids)
        self.assertEqual([i for i in range(max(per) + 1) if i not in per], [9, 10, 11, 12, 13])
        self.assertEqual(sorted(self.distinct, key=lambda s: (-len(s), s))[:5], ['REQUIRED_SIGNALS', 'isinstance', 'enumerate', 'read_text', 'self_test'])

    def test_no_documented_identifier_trigram_anchors(self):
        hits = []
        for path in ROOT.rglob("*.md"):
            if ".git" in path.parts:
                continue
            if "identifier-trigram" in path.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
