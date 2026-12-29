"""log_triage.py identifier-bigram distribution vs RUNBOOK.md (#4132). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.counts, Counter({'Da': 16, 'at': 142, 'ta': 66, 'aE': 16, 'Er': 25, 'rr': 33, 'ro': 97, 'or': 56, 'Se': 15, 'ee': 31, 'ed': 75, 'dT': 9, 'Tr': 9, 'ri': 71, 'ia': 48, 'ag': 51, 'ge': 62, 'Th': 7, 'hr': 31, 're': 157, 'es': 122, 'sh': 31, 'ho': 31, 'ol': 47, 'ld': 36, 'ds': 38, '_p': 20, 'pa': 47, 'ar': 69, 'rs': 37, 'se': 79, 'e_': 86, '_f': 26, 'fi': 32, 'in': 90, 'ni': 12, 'it': 21, 'te': 45, '_r': 46, 'ru': 12, 'un': 17, 'ns': 15, 'tr': 75, 'su': 72, 'ul': 28, 'lt': 32, 't_': 8, '_j': 2, 'js': 7, 'so': 22, 'on': 50, '_c': 9, 'co': 21, 'nt': 71, 'l_': 12, '_l': 4, 'lo': 63, 'og': 2, 'cl': 46, 'la': 13, 'as': 13, 'ss': 24, 'si': 27, 'if': 9, 'fy': 2, '_s': 13, 'en': 86, 'nd': 21, 'de': 33, 'er': 39, 'r_': 2, '_t': 12, 'ex': 13, 'xt': 10, '_w': 15, 'wr': 7, 'ix': 5, 'tu': 41, 'ur': 97, 'el': 26, 'lf': 17, 'f_': 3, 'st': 96, 'ma': 50, 'ai': 20, 'DE': 18, 'EF': 18, 'FA': 24, 'AU': 18, 'UL': 18, 'LT': 18, 'T_': 21, '_T': 3, 'TO': 9, 'OR': 9, 'RQ': 6, 'QU': 8, 'UE': 6, 'E_': 15, '_C': 16, 'CA': 3, 'AP': 6, 'CL': 6, 'LO': 6, 'OS': 8, 'SU': 6, 'UR': 12, 'RE': 10, '_W': 3, 'WA': 3, 'AR': 3, 'RN': 3, 'N_': 8, '_M': 9, 'MM': 6, '_F': 6, 'AI': 3, 'IL': 3, 'L_': 3, '_B': 3, 'BU': 3, 'RS': 3, 'ST': 6, '_R': 3, 'RO': 5, 'OW': 3, 'WS': 3, 'MA': 3, 'AX': 3, 'X_': 3, '_S': 6, 'SA': 3, 'AT': 6, 'TU': 3, 'RA': 3, 'TI': 3, 'IO': 3, 'ON': 4, '_P': 3, 'PC': 3, 'CT': 6, 'TA': 3, 'AL': 3, 'LE': 3, '_G': 3, 'GA': 3, 'P_': 3, 'AC': 3, 'CO': 7, 'OL': 7, 'LU': 7, 'UM': 7, 'MN': 7, 'NS': 7, 'FR': 2, 'OZ': 2, 'ZE': 2, 'EN': 2, 'EQ': 2, 'UI': 2, 'IR': 2, 'ED': 2, 'D_': 2, 'Ex': 1, 'xc': 4, 'ce': 12, 'ep': 5, 'pt': 13, 'ti': 47, 'io': 37, 'al': 78, 'le': 54, 'ow': 55, 'ws': 41, 'da': 4, 'ac': 24, 'va': 10, 'li': 49, 'id': 9, 'fl': 24, 'oa': 24, 'ch': 37, 'he': 20, 'ec': 39, 'ck': 27, 'mi': 22, 'is': 52, 'd_': 25, 'pi': 11, 'ic': 18, 'rt': 9, 'na': 27, '_o': 8, 'ou': 19, 'ut': 13, 'ts': 32, '_b': 18, 'bo': 9, 'ox': 4, 'ng': 19, 'g_': 7, '_e': 7, 'ev': 10, 've': 19, 'os': 45, '_m': 23, 'ax': 18, 'x_': 13, 'mm': 15, 'wa': 16, 'rn': 14, 'n_': 45, 'br': 17, 'ea': 29, 'h_': 9, 'od': 9, 'sa': 32, 'ra': 47, 'pc': 9, 'ct': 38, 'bu': 16, '_n': 12, 'no': 26, 'nc': 15, 'cr': 7, '_g': 10, 'ga': 12, 'ap': 33, 'ps': 7, 'fr': 14, 'oz': 14, 'ze': 14, 'an': 40, 'om': 31, 'ie': 34, 'pr': 10, 'op': 2, 'pe': 18, 'ty': 1, 'to': 25, 'rq': 5, 'qu': 11, 'ue': 21, 'ca': 5, 'fa': 14, 'il': 15, 'p_': 7, 'aw': 7, 'th': 58, 'lu': 13, 'um': 32, 'mn': 3, 'w_': 7, 'nu': 9, 'mb': 7, 'be': 17, 'gs': 17, 'gt': 4, 'hs': 4, 'cu': 14, 'ke': 4, 'ey': 4, 'im': 11, 'me': 43, 'vi': 4, 'us': 9, 'po': 9, 'iv': 3, 's_': 9, '_d': 10, 'di': 31, 'ir': 24, 'ne': 9, 'ba': 3, 'ad': 22, 'ry': 23, 'au': 7, 'ub': 7, 'ks': 6, 'tc': 9, 'rg': 29, 'gv': 2, '__': 6, 'am': 11, 'Op': 9, 'ob': 1, 'bj': 1, 'je': 1, 'Pa': 10, 'et': 14, 'oo': 5, 'rd': 2, 'pp': 15, 'jo': 6, 'oi': 6, 'ok': 5, 'tm': 2, 'mp': 6, 'nl': 4, 'ly': 4, 'Va': 2, 'eE': 6, 'Ar': 1, 'gu': 11, 'tP': 1, 'dd': 10, '_a': 11, 'sc': 3, 'ip': 7, 'ay': 3, 'yl': 3, 'xi': 3, 'Ty': 1, 'yp': 1, 'sf': 2, 'eq': 6, 'SE': 2, 'Un': 2, 'eD': 2, 'De': 3, 'JS': 1, 'SO': 1, 'ND': 1, 'ha': 2, 'dl': 2, 'dn': 4, 'du': 2, 'up': 4, 'pl': 6, 'zi': 2, 'Te': 1, 'em': 2, 'yD': 1, 'Di': 2, 'kw': 2, 'gp': 1, 'ny': 2, 'sy': 2, 'ys': 2, 'tR': 1, 'Re': 1, 'cs': 3, 'sv': 2, 'll': 1, 'pf': 1, 'sd': 1, 'sp': 2, 'tl': 1, 'td': 1, 'do': 1, 'oc': 1, 'c_': 1, 'lv': 1, 'ab': 1, 'bs': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 6129)
if __name__ == "__main__":
    unittest.main()
