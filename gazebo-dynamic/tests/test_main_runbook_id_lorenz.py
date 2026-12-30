"""main.py identifier lorenz curve distribution vs RUNBOOK.md (#4585). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1, 7: 1, 8: 1, 9: 1, 10: 1, 11: 1, 12: 1, 13: 1, 14: 1, 15: 1, 16: 1, 17: 1, 18: 1, 19: 1, 20: 1, 21: 1, 22: 1, 23: 1, 24: 1, 25: 1, 26: 1, 27: 1, 28: 1, 29: 1, 30: 1, 31: 1, 32: 1, 33: 1, 34: 1, 35: 1, 36: 1, 37: 1, 38: 1, 39: 1, 40: 1, 41: 1, 42: 1, 43: 1, 44: 1, 45: 1, 46: 1, 47: 1, 48: 1, 49: 1, 50: 1, 51: 1, 52: 1, 53: 1, 54: 1, 55: 1, 56: 1, 57: 1, 58: 1, 59: 1, 60: 1, 61: 1, 62: 1, 63: 1, 64: 1, 65: 1, 66: 1, 67: 1, 68: 1, 69: 1, 70: 1, 71: 1, 72: 1, 73: 1, 74: 1, 75: 1, 76: 1, 77: 1, 79: 1, 81: 1, 83: 1, 85: 1, 87: 1, 89: 1, 91: 1, 93: 1, 95: 1, 97: 1, 99: 1, 101: 1, 103: 1, 105: 1, 107: 1, 109: 1, 111: 1, 113: 1, 115: 1, 117: 1, 119: 1, 121: 1, 123: 1, 125: 1, 127: 1, 129: 1, 131: 1, 133: 1, 135: 1, 137: 1, 139: 1, 141: 1, 143: 1, 145: 1, 147: 1, 149: 1, 151: 1, 153: 1, 155: 1, 157: 1, 159: 1, 161: 1, 163: 1, 165: 1, 167: 1, 169: 1, 171: 1, 173: 1, 175: 1, 177: 1, 180: 1, 183: 1, 186: 1, 189: 1, 192: 1, 195: 1, 198: 1, 201: 1, 204: 1, 207: 1, 210: 1, 213: 1, 216: 1, 219: 1, 222: 1, 225: 1, 228: 1, 231: 1, 234: 1, 237: 1, 240: 1, 243: 1, 246: 1, 249: 1, 252: 1, 255: 1, 258: 1, 261: 1, 264: 1, 267: 1, 270: 1, 273: 1, 276: 1, 279: 1, 283: 1, 287: 1, 291: 1, 295: 1, 299: 1, 303: 1, 307: 1, 311: 1, 315: 1, 319: 1, 323: 1, 327: 1, 331: 1, 335: 1, 339: 1, 343: 1, 347: 1, 351: 1, 355: 1, 359: 1, 363: 1, 367: 1, 371: 1, 376: 1, 381: 1, 386: 1, 391: 1, 396: 1, 401: 1, 406: 1, 411: 1, 417: 1, 423: 1, 429: 1, 435: 1, 441: 1, 447: 1, 453: 1, 459: 1, 465: 1, 471: 1, 477: 1, 483: 1, 489: 1, 496: 1, 503: 1, 510: 1, 517: 1, 524: 1, 531: 1, 538: 1, 545: 1, 552: 1, 560: 1, 568: 1, 577: 1, 586: 1, 595: 1, 604: 1, 614: 1, 624: 1, 634: 1, 644: 1, 655: 1, 666: 1, 678: 1, 691: 1, 705: 1, 719: 1, 733: 1, 747: 1, 762: 1, 780: 1, 801: 1, 823: 1, 847: 1, 872: 1, 903: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 239)
if __name__ == "__main__":
    unittest.main()
