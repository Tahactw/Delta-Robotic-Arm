"""Identifier-quadgram parity for kinematics.py (Issue #4250, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifier-quadgrams = all overlapping length-4 substrings of each
identifier, as-is case; identifiers shorter than 4 contribute none.
Code-only divergence pinned: no identifier-quadgram anchors in repo
Markdown.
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


def _quadgrams(identifier):
    return [identifier[i:i + 4] for i in range(len(identifier) - 3)]


class TestKinematicsIdentQuadgram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [g for s in cls.ids for g in _quadgrams(s)]
        cls.dist = [g for s in cls.distinct for g in _quadgrams(s)]

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)
        self.assertEqual(len(self.occ), 138)
        self.assertEqual(len(self.dist), 66)
        self.assertEqual(len(set(self.occ)), 64)
        self.assertEqual(len(set(self.dist)), 64)

    def test_full_quadgram_distributions(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.occ).items())), {'2deg': 1, '2rad': 1, 'Erro': 5, 'PHIS': 3, 'Valu': 5, '__na': 1, '_nam': 1, 'ad2d': 1, 'alue': 5, 'ame_': 1, 'ands': 2, 'appe': 2, 'arct': 1, 'arra': 10, 'asar': 1, 'base': 3, 'bows': 3, 'cand': 2, 'ctan': 1, 'd2de': 1, 'deg2': 1, 'eErr': 5, 'eg2r': 1, 'elbo': 3, 'enum': 1, 'erat': 1, 'fini': 2, 'floa': 1, 'g2ra': 1, 'hape': 1, 'inal': 1, 'init': 2, 'isfi': 2, 'lbow': 3, 'lina': 1, 'loat': 1, 'lueE': 5, 'me__': 1, 'mera': 1, 'nalg': 1, 'name': 1, 'negb': 2, 'nite': 2, 'norm': 1, 'nume': 1, 'ound': 2, 'pend': 2, 'perp': 3, 'ppen': 2, 'prin': 2, 'rad2': 1, 'rate': 1, 'rcta': 1, 'rint': 2, 'roun': 2, 'rray': 10, 'rror': 5, 'sarr': 1, 'sfin': 2, 'shap': 1, 'sqrt': 2, 'tan2': 1, 'ueEr': 5, 'umer': 1}
        )
        self.assertEqual(
            dict(sorted(collections.Counter(self.dist).items())), {'2deg': 1, '2rad': 1, 'Erro': 1, 'PHIS': 1, 'Valu': 1, '__na': 1, '_nam': 1, 'ad2d': 1, 'alue': 1, 'ame_': 1, 'ands': 1, 'appe': 1, 'arct': 1, 'arra': 2, 'asar': 1, 'base': 1, 'bows': 1, 'cand': 1, 'ctan': 1, 'd2de': 1, 'deg2': 1, 'eErr': 1, 'eg2r': 1, 'elbo': 1, 'enum': 1, 'erat': 1, 'fini': 1, 'floa': 1, 'g2ra': 1, 'hape': 1, 'inal': 1, 'init': 1, 'isfi': 1, 'lbow': 1, 'lina': 1, 'loat': 1, 'lueE': 1, 'me__': 1, 'mera': 1, 'nalg': 1, 'name': 1, 'negb': 1, 'nite': 1, 'norm': 1, 'nume': 1, 'ound': 1, 'pend': 1, 'perp': 1, 'ppen': 1, 'prin': 1, 'rad2': 1, 'rate': 1, 'rcta': 1, 'rint': 1, 'roun': 1, 'rray': 2, 'rror': 1, 'sarr': 1, 'sfin': 1, 'shap': 1, 'sqrt': 1, 'tan2': 1, 'ueEr': 1, 'umer': 1}
        )

    def test_max_and_top_quadgrams(self):
        occ = collections.Counter(self.occ)
        dist = collections.Counter(self.dist)
        self.assertEqual(max(occ.values()), 10)
        self.assertEqual(
            sorted(k for k, v in occ.items() if v == max(occ.values())),
            ['arra', 'rray'],
        )
        self.assertEqual(max(dist.values()), 2)
        self.assertEqual(
            sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('arra', 10), ('rray', 10), ('Erro', 5), ('Valu', 5), ('alue', 5), ('eErr', 5), ('lueE', 5), ('rror', 5), ('ueEr', 5), ('PHIS', 3)],
        )
        self.assertEqual(
            sorted(dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('arra', 2), ('rray', 2), ('2deg', 1), ('2rad', 1), ('Erro', 1), ('PHIS', 1), ('Valu', 1), ('__na', 1), ('_nam', 1), ('ad2d', 1)],
        )

    def test_no_quadgram_per_identifier_absent_and_longest(self):
        self.assertEqual(sum(len(s) < 4 for s in self.ids), 151)
        self.assertEqual(
            sum(len(s) < 4 for s in self.distinct), 35
        )
        self.assertEqual(
            sorted({s for s in self.ids if len(s) < 4}), ['A', 'L1', 'L2', 'L2e', 'Rb', 'Rp', 'S', 'ZB', 'a', 'abs', 'all', 'b', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'h', 'h2', 'i', 'ik', 'key', 'max', 'np', 'p', 'phi', 'q', 'qs', 'r2', 'sin', 't', 'u', 'v']
        )
        per = collections.Counter(len(_quadgrams(s)) for s in self.ids)
        self.assertEqual(dict(sorted(per.items())), {0: 151, 1: 14, 2: 17, 3: 6, 4: 4, 5: 3, 6: 1, 7: 5})
        self.assertEqual(
            dict(sorted(collections.Counter(
                len(_quadgrams(s)) for s in self.distinct).items())),
            {0: 35, 1: 6, 2: 6, 3: 3, 4: 4, 5: 2, 6: 1, 7: 1},
        )
        self.assertEqual(
            [i for i in range(max(per) + 1) if i not in per], []
        )
        self.assertEqual(
            sorted(self.distinct, key=lambda s: (-len(s), s))[:5],
            ['ValueError', 'enumerate', '__name__', 'isfinite', 'arctan2'],
        )

    def test_no_documented_identifier_quadgram_anchors(self):
        hits = []
        for path in ROOT.rglob("*.md"):
            if ".git" in path.parts:
                continue
            if "identifier-quadgram" in path.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
