"""closure_report.py identifier-bigram distribution vs FILE_MAP.md (#4134). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class IdBigrams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter()
        for i in ids:
            for a, b in zip(i, i[1:]):
                cls.counts[a + b] += 1
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'pe': 5, 'er': 33, 'rc': 3, 'ce': 3, 'en': 23, 'nt': 24, 'ti': 2, 'il': 13, 'le': 13, 'su': 7, 'um': 10, 'mm': 13, 'ma': 13, 'ar': 29, 'ri': 14, 'iz': 3, 'ze': 3, 'se': 26, 'ee': 8, 'ed': 15, 'd_': 10, '_l': 4, 'la': 4, 'ab': 8, 'be': 4, 'el': 10, 're': 30, 'ea': 13, 'ad': 16, '_c': 2, 'cl': 2, 'lo': 21, 'os': 10, 'ur': 2, 'fi': 6, 'e_': 5, '_d': 3, 'di': 17, 'ig': 16, 'ge': 14, 'es': 44, 'st': 59, 'ep': 2, 'po': 2, 'or': 26, 'rt': 5, 'lf': 3, 'f_': 3, '_t': 3, 'te': 11, 'de': 21, 'ef': 2, 'fa': 9, 'au': 2, 'ul': 2, 'lt': 2, 't_': 2, '_p': 2, 'pa': 44, 'at': 69, 'th': 43, 'hs': 7, 'ai': 9, 'in': 20, 'CO': 6, 'OL': 6, 'LU': 6, 'UM': 6, 'MN': 6, 'fl': 12, 'oa': 11, 'ic': 4, 'ct': 6, 'tr': 13, 'va': 18, 'al': 22, 'lu': 22, 'ue': 22, 'pc': 2, 'rd': 8, 'ra': 8, 'an': 9, 'nk': 7, 'ow': 7, 'hi': 3, 'gh': 3, 'hr': 7, 'sh': 8, 'ho': 7, 'ol': 7, 'ld': 10, 'ds': 7, 'tc': 3, 'ch': 6, 'li': 11, 'is': 7, 'wa': 3, 'rn': 6, 'n_': 3, '_m': 10, 'l_': 7, 'he': 6, 'ts': 18, 'wo': 6, 'rs': 15, 'ta': 15, 'tt': 2, 'rg': 14, 'gv': 2, 'gs': 6, '__': 6, '_n': 1, 'na': 10, 'am': 10, 'me': 15, 'so': 3, 'oo': 1, 'ei': 1, 'ha': 5, 'nd': 5, 'dl': 4, 'ro': 8, 'md': 1, 'd5': 1, 'hu': 2, 'un': 5, 'ex': 3, 'xd': 1, 'pr': 10, 'ne': 3, 'it': 3, 'em': 1, 'ms': 1, 'ir': 1, 'jo': 1, 'oi': 1, 'Ar': 1, 'gu': 5, 'tP': 1, 'Pa': 1, 'dd': 4, '_a': 5, 'cs': 2, 'sv': 2, 'xi': 1, 'Va': 4, 'eE': 4, 'Er': 5, 'rr': 7, 'ax': 2, 'ba': 5, 'as': 6, 'op': 2, 'Di': 1, 'tR': 1, 'Re': 1, 'aw': 3, 'hl': 1, 'ib': 1, 'co': 3, 'ou': 4, 'bs': 4, 'sp': 1, '_f': 1, 'gl': 2, 'ob': 2, 'gp': 1, 'do': 1, 'oc': 1, 'c_': 1, 'OS': 1, 'SE': 1, 'sy': 3, 'ys': 3, 'ie': 3, 'dn': 3, 'ip': 1, 'up': 2, 'pd': 1, 'da': 1, 'td': 2, 'gr': 1, 'ap': 1, 'pp': 1, 'xc': 1, 'et': 1, 'fo': 1, 'rm': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1459)
if __name__ == "__main__":
    unittest.main()
