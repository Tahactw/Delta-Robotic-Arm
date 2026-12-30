"""Identifier-quadgram parity for hw_interface_check.py (Issue #4249, static, no sim).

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


def _quadgrams(identifier):
    return [identifier[i:i + 4] for i in range(len(identifier) - 3)]


class TestHwInterfaceCheckIdentQuadgram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [g for s in cls.ids for g in _quadgrams(s)]
        cls.dist = [g for s in cls.distinct for g in _quadgrams(s)]

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)
        self.assertEqual(len(self.occ), 412)
        self.assertEqual(len(self.dist), 142)
        self.assertEqual(len(set(self.occ)), 139)
        self.assertEqual(len(set(self.dist)), 139)

    def test_full_quadgram_distributions(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.occ).items())), {'CTED': 2, 'D_SI': 2, 'ECTE': 2, 'ED_S': 2, 'EQUI': 2, 'EXPE': 2, 'GNAL': 2, 'IGNA': 2, 'IRED': 2, 'NALS': 2, 'PECT': 2, 'Path': 4, 'QUIR': 2, 'RED_': 2, 'REQU': 2, 'SIGN': 2, 'UIRE': 2, 'XPEC': 2, '_SIG': 2, '__fi': 3, '__na': 1, '_asc': 1, '_fil': 3, '_nam': 1, '_tes': 2, '_tex': 2, 'ad_t': 2, 'ame_': 1, 'ames': 2, 'ance': 3, 'ange': 1, 'appe': 9, 'aren': 6, 'args': 4, 'argv': 4, 'asci': 1, 'chec': 5, 'cols': 3, 'cont': 6, 'coun': 1, 'ctio': 4, 'd_te': 2, 'derr': 1, 'dict': 1, 'dump': 1, 'e_as': 1, 'ead_': 2, 'eeze': 3, 'elf_': 2, 'ensu': 1, 'enum': 1, 'erat': 1, 'erro': 15, 'esol': 3, 'exis': 2, 'exit': 1, 'f_te': 2, 'file': 4, 'fini': 1, 'floa': 1, 'free': 3, 'good': 4, 'heck': 5, 'ile_': 3, 'imit': 7, 'init': 1, 'inst': 3, 'isfi': 1, 'isin': 3, 'issi': 3, 'ists': 2, 'item': 3, 'json': 3, 'le__': 3, 'lf_t': 2, 'limi': 7, 'list': 1, 'load': 2, 'loat': 1, 'main': 2, 'math': 1, 'me__': 1, 'mera': 1, 'miss': 3, 'mits': 7, 'name': 3, 'nite': 1, 'nsta': 3, 'nsur': 1, 'ntra': 6, 'nume': 1, 'oads': 2, 'olve': 3, 'ontr': 6, 'orte': 1, 'ount': 1, 'pare': 6, 'path': 8, 'pend': 9, 'ppen': 9, 'prin': 4, 'ract': 6, 'rang': 1, 'rate': 1, 're_a': 1, 'read': 2, 'reez': 3, 'rent': 6, 'reso': 3, 'rint': 4, 'rors': 15, 'rror': 15, 'rted': 1, 'scii': 1, 'self': 2, 'sfin': 1, 'sing': 3, 'sins': 3, 'solv': 3, 'sort': 1, 'ssin': 3, 'stan': 3, 'stde': 1, 'suct': 4, 'sure': 1, 'tanc': 3, 'tder': 1, 'tems': 3, 'test': 2, 'text': 4, 'tion': 4, 'trac': 6, 'ucti': 4, 'umer': 1, 'umps': 1, 'ure_': 1, 'walk': 4, 'want': 6, 'xist': 2}
        )
        self.assertEqual(
            dict(sorted(collections.Counter(self.dist).items())), {'CTED': 1, 'D_SI': 1, 'ECTE': 1, 'ED_S': 1, 'EQUI': 1, 'EXPE': 1, 'GNAL': 1, 'IGNA': 1, 'IRED': 1, 'NALS': 1, 'PECT': 1, 'Path': 1, 'QUIR': 1, 'RED_': 1, 'REQU': 1, 'SIGN': 1, 'UIRE': 1, 'XPEC': 1, '_SIG': 1, '__fi': 1, '__na': 1, '_asc': 1, '_fil': 1, '_nam': 1, '_tes': 1, '_tex': 1, 'ad_t': 1, 'ame_': 1, 'ames': 1, 'ance': 1, 'ange': 1, 'appe': 1, 'aren': 1, 'args': 1, 'argv': 1, 'asci': 1, 'chec': 1, 'cols': 1, 'cont': 1, 'coun': 1, 'ctio': 1, 'd_te': 1, 'derr': 1, 'dict': 1, 'dump': 1, 'e_as': 1, 'ead_': 1, 'eeze': 1, 'elf_': 1, 'ensu': 1, 'enum': 1, 'erat': 1, 'erro': 1, 'esol': 1, 'exis': 1, 'exit': 1, 'f_te': 1, 'file': 2, 'fini': 1, 'floa': 1, 'free': 1, 'good': 1, 'heck': 1, 'ile_': 1, 'imit': 1, 'init': 1, 'inst': 1, 'isfi': 1, 'isin': 1, 'issi': 1, 'ists': 1, 'item': 1, 'json': 1, 'le__': 1, 'lf_t': 1, 'limi': 1, 'list': 1, 'load': 1, 'loat': 1, 'main': 1, 'math': 1, 'me__': 1, 'mera': 1, 'miss': 1, 'mits': 1, 'name': 2, 'nite': 1, 'nsta': 1, 'nsur': 1, 'ntra': 1, 'nume': 1, 'oads': 1, 'olve': 1, 'ontr': 1, 'orte': 1, 'ount': 1, 'pare': 1, 'path': 1, 'pend': 1, 'ppen': 1, 'prin': 1, 'ract': 1, 'rang': 1, 'rate': 1, 're_a': 1, 'read': 1, 'reez': 1, 'rent': 1, 'reso': 1, 'rint': 1, 'rors': 1, 'rror': 1, 'rted': 1, 'scii': 1, 'self': 1, 'sfin': 1, 'sing': 1, 'sins': 1, 'solv': 1, 'sort': 1, 'ssin': 1, 'stan': 1, 'stde': 1, 'suct': 1, 'sure': 1, 'tanc': 1, 'tder': 1, 'tems': 1, 'test': 1, 'text': 2, 'tion': 1, 'trac': 1, 'ucti': 1, 'umer': 1, 'umps': 1, 'ure_': 1, 'walk': 1, 'want': 1, 'xist': 1}
        )

    def test_max_and_top_quadgrams(self):
        occ = collections.Counter(self.occ)
        dist = collections.Counter(self.dist)
        self.assertEqual(max(occ.values()), 15)
        self.assertEqual(
            sorted(k for k, v in occ.items() if v == max(occ.values())),
            ['erro', 'rors', 'rror'],
        )
        self.assertEqual(max(dist.values()), 2)
        self.assertEqual(
            sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('erro', 15), ('rors', 15), ('rror', 15), ('appe', 9), ('pend', 9), ('ppen', 9), ('path', 8), ('imit', 7), ('limi', 7), ('mits', 7)],
        )
        self.assertEqual(
            sorted(dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('file', 2), ('name', 2), ('text', 2), ('CTED', 1), ('D_SI', 1), ('ECTE', 1), ('ED_S', 1), ('EQUI', 1), ('EXPE', 1), ('GNAL', 1)],
        )

    def test_no_quadgram_per_identifier_absent_and_longest(self):
        self.assertEqual(sum(len(s) < 4 for s in self.ids), 53)
        self.assertEqual(
            sum(len(s) < 4 for s in self.distinct), 12
        )
        self.assertEqual(
            sorted({s for s in self.ids if len(s) < 4}), ['PID', 'bad', 'e', 'get', 'i', 'k', 'key', 'len', 's', 'sys', 'v', 'x']
        )
        per = collections.Counter(len(_quadgrams(s)) for s in self.ids)
        self.assertEqual(dict(sorted(per.items())), {0: 53, 1: 49, 2: 20, 3: 44, 4: 10, 5: 13, 6: 5, 7: 3, 9: 1, 13: 2})
        self.assertEqual(
            dict(sorted(collections.Counter(
                len(_quadgrams(s)) for s in self.distinct).items())),
            {0: 12, 1: 16, 2: 9, 3: 8, 4: 3, 5: 5, 6: 3, 7: 1, 9: 1, 13: 1},
        )
        self.assertEqual(
            [i for i in range(max(per) + 1) if i not in per], [8, 10, 11, 12]
        )
        self.assertEqual(
            sorted(self.distinct, key=lambda s: (-len(s), s))[:5],
            ['REQUIRED_SIGNALS', 'ensure_ascii', 'isinstance', 'enumerate', 'read_text'],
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
