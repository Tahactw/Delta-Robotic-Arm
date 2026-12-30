"""validate_world.py identifier-bigram distribution vs RUNBOOK.md (#4133). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({'Re': 17, 'ef': 59, 'fe': 31, 'er': 124, 're': 230, 'en': 264, 'nc': 37, 'ce': 37, 'Fi': 4, 'il': 30, 'le': 126, 'eR': 6, 'ep': 68, 'po': 67, 'or': 123, 'rt': 85, 'di': 42, 'is': 52, 'sc': 6, 'co': 33, 'ov': 2, 've': 42, 'r_': 10, '_i': 4, 'in': 121, 'np': 6, 'pu': 6, 'ut': 9, 'ts': 78, 'el': 139, 'em': 104, 'me': 148, 'nt': 215, 't_': 30, '_p': 27, 'pa': 135, 'at': 168, 'th': 104, 'nv': 4, 'v_': 3, 'hs': 18, 'es': 110, 'so': 48, 'ol': 48, 'lv': 35, 'va': 67, 'al': 83, 'li': 77, 'id': 46, 'da': 28, 'te': 111, 'e_': 14, '_f': 13, 'fi': 35, 'nd': 92, 'de': 50, '_t': 16, 'ex': 66, 'xt': 50, 'bu': 2, 'ui': 2, 'ld': 20, 'd_': 33, 'ar': 112, 'rs': 35, 'se': 58, 'ma': 17, 'ai': 9, 'SC': 2, 'CO': 4, 'OP': 2, 'PE': 2, 'ED': 4, 'D_': 4, '_N': 6, 'NA': 4, 'AM': 4, 'ME': 7, 'E_': 11, '_T': 12, 'TA': 12, 'AG': 12, 'GS': 12, 'RE': 11, 'EQ': 2, 'QU': 2, 'UI': 2, 'IR': 2, 'BO': 2, 'OO': 2, 'OL': 4, 'LE': 2, 'EA': 2, 'AN': 2, 'N_': 6, 'NU': 3, 'UM': 3, 'ER': 3, 'RI': 6, 'IC': 3, 'C_': 3, '_A': 3, 'AR': 3, 'IT': 8, 'TY': 3, 'PO': 2, 'OS': 6, 'SI': 2, 'TI': 4, 'IV': 4, 'VE': 4, 'NO': 7, 'ON': 5, 'NE': 2, 'EG': 2, 'GA': 2, 'AT': 2, 'LO': 2, 'OR': 4, 'R_': 2, 'NF': 3, 'FI': 3, 'IN': 5, 'NI': 3, 'TE': 5, '_R': 5, 'SY': 2, 'YS': 2, 'ST': 2, 'EM': 2, 'M_': 2, '_P': 2, 'PL': 2, 'LU': 2, 'UG': 2, 'GI': 2, 'ta': 64, 'ac': 2, 'cl': 2, 'la': 5, 'as': 3, 'ss': 9, 'ad': 20, 'dd': 17, 'st': 100, 'tr': 68, '__': 10, 'ni': 17, 'it': 51, 'ir': 15, '_e': 15, 'xi': 9, 'ti': 29, 'ng': 13, '_m': 8, 'mo': 26, 'od': 36, 'l_': 15, '_u': 2, 'ur': 9, 'ri': 41, 'pl': 17, 'lu': 73, 'ug': 12, 'gi': 12, 's_': 19, 'ty': 11, 'y_': 8, '_d': 18, 'io': 21, 'on': 47, '_r': 10, 'Ar': 2, 'rg': 21, 'gu': 8, 'um': 25, 'tP': 2, 'Pa': 42, 'ic': 16, 'ct': 18, 'om': 3, 'mp': 3, 'pi': 2, 'IG': 2, 'GN': 2, 'EC': 2, 'CA': 2, 'AS': 2, 'SE': 6, 'ki': 13, 'ue': 62, 'tu': 8, 'us': 12, 'ed': 37, '_x': 3, 'xm': 3, 'ml': 3, 'bo': 4, 'oo': 38, 'sd': 5, 'df': 4, 'f_': 4, '_v': 4, 'si': 7, 'ls': 3, 'nk': 13, 'ks': 3, 'jo': 13, 'oi': 13, 'ns': 13, 'na': 48, 'am': 39, 'nu': 3, 'c_': 3, 'to': 11, 'ok': 11, 'ke': 14, '_c': 3, 'ch': 21, 'he': 9, 'ec': 3, 'ck': 3, 'rr': 46, 'ro': 87, 'wa': 9, 'rn': 9, 'gs': 13, 'pr': 4, 'op': 3, 'pe': 40, 'fo': 11, 'ou': 21, 'un': 17, 'cr': 2, 'ip': 15, 'pt': 11, 'ca': 24, 'an': 35, 'cu': 6, 'n_': 7, 'ap': 28, 'pp': 37, 'ib': 16, 'bl': 5, 'g_': 3, '_g': 5, 'gr': 9, 'up': 17, 'ps': 4, 'im': 4, 'mi': 4, 'ne': 18, 'gp': 2, 'gv': 3, 'js': 2, 'ci': 3, 'ie': 6, '_n': 19, 'Op': 9, 'lf': 25, 'El': 8, 'ab': 8, 'be': 3, 'ag': 49, 'wo': 9, 'rl': 10, 'ot': 37, 'ra': 12, 'aw': 8, 'Er': 8, 'eE': 4, 'ge': 24, 'et': 19, 'su': 11, 'hi': 6, 'fa': 1, 'au': 1, 'ul': 2, 'lt': 1, 'td': 2, 'k_': 6, '_l': 4, 'kn': 3, 'no': 13, 'ow': 16, 'wn': 3, 'av': 2, 'vi': 3, 'll': 4, 'lo': 22, 'we': 13, 'tx': 8, 'tt': 21, 'sa': 7, '_a': 8, 'ay': 2, 'yl': 2, 'oa': 6, 'ny': 6, '_w': 1, 'Sy': 1, 'ys': 2, 'mE': 1, 'Ex': 1, 'Se': 6, 'eq': 6, 'qu': 9, 'ET': 10, 'ev': 1, 'sp': 4, 'nq': 3, 'uo': 3, 'sw': 6, 'wi': 6, 'xp': 5, 'du': 7, 'bs': 3, 'ea': 5, '_b': 1, 'by': 1, 'yt': 1, 'fr': 1, 'ms': 4, 'wh': 2, 'af': 2, 'fl': 4, 'Va': 3, 'mm': 2, 'ry': 2, 'tc': 10, 'os': 2, 'cw': 5, 'wd': 5, 'It': 2, 'lp': 1, 'ds': 1, 'mn': 2, 'xc': 3, 'rc': 2, 'sf': 3, 'Co': 1, 'sy': 1, 'gl': 3, 'ob': 3, 'b_': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 6884)
if __name__ == "__main__":
    unittest.main()
