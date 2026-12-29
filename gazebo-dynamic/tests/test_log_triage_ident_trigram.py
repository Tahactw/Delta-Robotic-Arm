"""Identifier-trigram parity for log_triage.py (Issue #4161, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Code-only divergence pinned: no identifier-trigram anchors in repo Markdown.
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
    return out


def _trigrams(identifier):
    return [identifier[i:i + 3] for i in range(len(identifier) - 2)]


class TestLogTriageIdentTrigram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [t for s in cls.ids for t in _trigrams(s)]
        cls.dist = [t for s in cls.distinct for t in _trigrams(s)]

    def test_totals(self):
        self.assertEqual(len(self.ids), 1014)
        self.assertEqual(len(self.distinct), 196)
        self.assertEqual(len(self.occ), 5193)
        self.assertEqual(len(self.dist), 1192)
        self.assertEqual(len(set(self.occ)), 652)
        self.assertEqual(len(set(self.dist)), 652)

    def test_per_identifier_distributions(self):
        self.assertEqual(
            dict(sorted(collections.Counter(len(_trigrams(s)) for s in self.ids).items())),
            {0: 85, 1: 125, 2: 142, 3: 120, 4: 130, 5: 48, 6: 48, 7: 72, 8: 84, 9: 25, 10: 12, 11: 7, 12: 26, 13: 17, 14: 7, 15: 18, 16: 23, 17: 5, 19: 4, 21: 10, 22: 3, 24: 3},
        )
        self.assertEqual(
            dict(sorted(collections.Counter(len(_trigrams(s)) for s in self.distinct).items())),
            {0: 10, 1: 20, 2: 21, 3: 24, 4: 24, 5: 11, 6: 15, 7: 12, 8: 16, 9: 6, 10: 2, 11: 2, 12: 8, 13: 4, 14: 2, 15: 4, 16: 8, 17: 1, 19: 1, 21: 3, 22: 1, 24: 1},
        )

    def test_max_and_top_trigrams(self):
        occ = collections.Counter(self.occ)
        dist = collections.Counter(self.dist)
        self.assertEqual(max(occ.values()), 60)
        self.assertEqual(max(dist.values()), 10)
        self.assertEqual(sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('res', 60), ('row', 55), ('age', 47), ('iag', 47), ('ria', 47), ('ure', 42), ('ows', 41), ('tri', 40), ('clo', 37), ('los', 37)])
        self.assertEqual(sorted(dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('row', 10), ('ows', 8), ('rat', 8), ('sta', 8), ('tur', 8), ('ure', 8), ('Err', 7), ('_ro', 7), ('atu', 7), ('clo', 7)])

    def test_no_trigram_absent_and_longest(self):
        self.assertEqual(sum(len(s) < 3 for s in self.ids), 85)
        self.assertEqual(sum(len(s) < 3 for s in self.distinct), 10)
        self.assertEqual(sorted({s for s in self.ids if len(s) < 3}), ['a', 'b', 'c', 'cl', 'd', 'i', 'ok', 'r', 't', 'v'])
        per = collections.Counter(len(_trigrams(s)) for s in self.ids)
        self.assertEqual([i for i in range(max(per) + 1) if i not in per], [18, 20, 23])
        self.assertEqual(sorted(self.distinct, key=lambda s: (-len(s), s))[:5], ['DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'closure_breach_episodes'])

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
