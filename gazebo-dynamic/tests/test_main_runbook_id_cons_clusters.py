"""main.py identifier consonant-cluster distribution vs RUNBOOK.md (#4372). Static."""
import ast, re, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
class IdConsClusters(unittest.TestCase):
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
            for m in re.findall(r"[bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ]+", i):
                cls.counts[m] += 1
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'d': 88, 't': 158, 'ct': 20, 'pd': 5, 'v': 38, 's': 184, 'n': 69, 'mg': 4, 'cb': 8, 'p': 99, 'ph': 7, 'st': 38, 'nd': 7, 'q': 18, 'b': 44, 'lt': 19, 'r': 94, 'l': 86, 'm': 139, 'try': 9, 'c': 103, 'rd': 5, 'dw': 4, 'll': 7, 'wr': 9, 'rgs': 32, 'nv': 8, 'SC': 18, 'V': 8, 'S': 12, 'N': 4, 'R': 9, 'L': 10, 'SM': 6, 'sm': 6, 'fr': 32, 'HSV': 6, 'tr': 8, 'ck': 9, 'cs': 4, 'ch': 4, 'cfg': 3, 'rv': 4, 'DT': 2, 'CH': 2, 'NK': 2, 'C': 5, 'NTR': 3, 'h': 4, 'nt': 23, 'H': 10, 'M': 4, 'B': 2, 'X': 8, 'nts': 30, 'dx': 6, 'rs': 18, 'f': 23, 'rr': 16, 'ns': 7, 'rt': 5, 'rg': 23, 'ntP': 1, 'dd': 9, 'Sc': 1, 'sp': 3, 'x': 30, 'Tr': 1, 'nM': 1, 'ts': 9, 'k': 7, 'y': 22, 'bscr': 4, 'g': 12, 'msg': 6, 'P': 2, 'dv': 4, 'Str': 4, 'ngMsg': 4, 'D': 2, 'bl': 6, 'rC': 1, 'nf': 1, 'sdf': 1, 'ntr': 1, 'cl': 5, 'vm': 7, 'T': 7, 'dr': 3, 'ft': 3, 'ng': 2, 'py': 4, 'xc': 4, 'pt': 6, 'fl': 10, 'sh': 6, 'th': 3, 'rn': 2, 'rgp': 1, 'str': 4, 'sc': 5, 'ncy': 2, 'ms': 4, 'rM': 1, 'dt': 2, 'z': 10, 'rts': 3, 'ngl': 3, 'tT': 6, 'xt': 6, 'F': 6, 'NT': 6, 'RSH': 6, 'Y': 6, 'MPL': 6, 'j': 1, 'np': 10, 'thS': 1, 'gm': 1, 'ngth': 1, 'nm': 4, 'fh': 7, 'pr': 3, 'std': 1, 'sys': 2, 'pply': 1, 'ght': 1, 'w': 1, 'dth': 1, 'spl': 2, 'cv': 22, 'Wr': 2, 'PL': 1, 'Z': 1, 'cc': 1, 'ss': 1, 'kg': 1, 'mp': 1, 'mps': 1, 'pp': 2, 'rry': 2, 'pl': 2, 'sl': 1, 'tl': 1, 'rcl': 1, 'rcc': 1, 'bx': 2, 'by': 2, 'mm': 1, 'ry': 1, 'js': 2, 'SL': 1, 'XY': 1, 'NG': 1, 'mb': 1, 'ff': 1, 'cvtC': 1, 'RGB': 1, 'BGR': 1, 'bs': 5, 'typ': 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 2009)
if __name__ == "__main__":
    unittest.main()
