"""metrics_report.py identifier consonant-cluster distribution vs FILE_MAP.md (#4374). Static."""
import ast, re, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({'S': 21, 'r': 266, 'sSt': 7, 'ts': 23, 'T': 12, 'rq': 45, 'St': 3, 'F': 9, 'l': 196, 'R': 18, 'p': 163, 'rt': 77, 'rs': 17, 's': 184, 'd': 78, 'fl': 25, 't': 166, 'mm': 13, 'z': 3, 'sc': 4, 'v': 67, 'np': 6, 'n': 104, 'lyz': 2, 'f': 26, 'm': 103, 'rk': 2, 'pl': 7, 'c': 101, 'ggr': 3, 'g': 12, 'fmt': 14, 'nd': 43, 'xt': 7, 'b': 7, 'ld': 10, 'D': 6, 'LT': 3, 'RQ': 6, 'L': 5, 'M': 3, 'CL': 2, 'C': 5, 'MNS': 2, 'TR': 2, 'CK': 2, 'NG': 2, 'cl': 33, 'ss': 3, 'dd': 9, 'mn': 33, 'str': 28, 'rg': 5, 'ntP': 2, 'nt': 54, 'mp': 3, 'GN': 3, 'bs': 16, 'rms': 2, 'x': 16, 'mpl': 4, 'rc': 5, 'k': 13, 'th': 41, 'ws': 25, 'mns': 17, 'by': 3, 'j': 13, 'tr': 7, 'ck': 7, 'ng': 9, 'nv': 5, 'lls': 5, 'w': 36, 'rn': 13, 'ngs': 11, 'tch': 20, 'pt': 20, 'scr': 2, 'ct': 11, 'ry': 13, 'st': 26, 'P': 13, 'ch': 3, 'rts': 14, 'q': 12, 'rgp': 2, 'rgv': 3, 'rgs': 7, 'ths': 3, 'js': 2, 'rch': 1, 'bj': 2, 'V': 3, 'rr': 9, 'ldn': 4, 'thr': 3, 'sh': 4, 'ks': 4, 'pp': 33, 'yl': 2, 'll': 1, 'Syst': 1, 'sf': 1, 'nc': 4, 'lv': 6, 'h': 4, 'ndl': 2, 'xd': 1, 'pr': 5, 'gr': 2, 'sqrt': 1, 'xp': 1, 'cwd': 2, 'ctR': 1, 'ms': 2, 'bl': 1, 'std': 3, 'mps': 1, 'gl': 4, 'csv': 1, 'ny': 1, 'sys': 3, 'sd': 1, 'y': 4, 'xc': 1, 'shl': 1, 'byt': 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 2575)
if __name__ == "__main__":
    unittest.main()
