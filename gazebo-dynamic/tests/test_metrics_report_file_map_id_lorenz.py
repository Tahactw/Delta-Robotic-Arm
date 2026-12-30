"""metrics_report.py identifier lorenz curve distribution vs FILE_MAP.md (#4587). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
class IdLorenz(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        freq = sorted(Counter(ids).values())
        cum = []
        s = 0
        for v in freq:
            s += v
            cum.append(s)
        cls.counts = Counter(cum)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1, 7: 1, 8: 1, 9: 1, 10: 1, 11: 1, 12: 1, 13: 1, 14: 1, 15: 1, 16: 1, 17: 1, 18: 1, 19: 1, 20: 1, 21: 1, 22: 1, 23: 1, 24: 1, 25: 1, 26: 1, 28: 1, 30: 1, 32: 1, 34: 1, 36: 1, 38: 1, 40: 1, 42: 1, 44: 1, 46: 1, 48: 1, 50: 1, 52: 1, 54: 1, 56: 1, 58: 1, 60: 1, 62: 1, 64: 1, 66: 1, 68: 1, 70: 1, 72: 1, 74: 1, 76: 1, 78: 1, 80: 1, 82: 1, 84: 1, 86: 1, 88: 1, 90: 1, 92: 1, 94: 1, 96: 1, 98: 1, 100: 1, 102: 1, 104: 1, 107: 1, 110: 1, 113: 1, 116: 1, 119: 1, 122: 1, 125: 1, 128: 1, 131: 1, 134: 1, 137: 1, 140: 1, 143: 1, 146: 1, 149: 1, 152: 1, 155: 1, 158: 1, 161: 1, 164: 1, 167: 1, 170: 1, 173: 1, 176: 1, 179: 1, 182: 1, 185: 1, 188: 1, 191: 1, 194: 1, 197: 1, 200: 1, 203: 1, 207: 1, 211: 1, 215: 1, 219: 1, 223: 1, 227: 1, 231: 1, 235: 1, 239: 1, 243: 1, 247: 1, 251: 1, 255: 1, 259: 1, 263: 1, 267: 1, 272: 1, 277: 1, 282: 1, 287: 1, 292: 1, 297: 1, 302: 1, 307: 1, 312: 1, 317: 1, 322: 1, 327: 1, 332: 1, 338: 1, 344: 1, 350: 1, 356: 1, 362: 1, 368: 1, 374: 1, 380: 1, 386: 1, 392: 1, 398: 1, 404: 1, 411: 1, 418: 1, 426: 1, 435: 1, 444: 1, 453: 1, 463: 1, 473: 1, 483: 1, 493: 1, 503: 1, 513: 1, 524: 1, 535: 1, 548: 1, 561: 1, 574: 1, 587: 1, 601: 1, 615: 1, 630: 1, 646: 1, 664: 1, 682: 1, 700: 1, 720: 1, 742: 1, 764: 1, 787: 1, 812: 1, 838: 1, 871: 1, 937: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 172)
if __name__ == "__main__":
    unittest.main()
