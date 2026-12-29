"""metrics_report.py identifier zipf rank-frequency distribution vs FILE_MAP.md (#4524). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
class IdZipf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        freq = sorted(Counter(ids).values(), reverse=True)
        cls.counts = Counter((r + 1) * v for r, v in enumerate(freq))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({66: 2, 78: 1, 100: 1, 115: 1, 132: 1, 154: 2, 160: 2, 162: 2, 180: 1, 198: 1, 192: 1, 195: 1, 196: 1, 210: 2, 208: 1, 221: 1, 234: 4, 247: 1, 220: 3, 231: 3, 230: 3, 240: 6, 250: 3, 260: 4, 270: 6, 252: 5, 261: 2, 248: 3, 224: 2, 204: 1, 216: 2, 222: 2, 228: 3, 246: 3, 258: 3, 264: 4, 235: 1, 245: 1, 255: 2, 265: 1, 275: 1, 280: 3, 285: 2, 290: 2, 236: 2, 244: 2, 256: 2, 268: 2, 272: 2, 276: 3, 284: 2, 288: 3, 292: 2, 296: 1, 225: 1, 237: 1, 243: 1, 249: 1, 267: 1, 273: 1, 279: 1, 282: 2, 291: 1, 294: 1, 297: 1, 300: 1, 303: 1, 306: 1, 309: 1, 312: 1, 315: 1, 318: 1, 321: 1, 218: 1, 226: 1, 232: 1, 238: 1, 242: 1, 254: 1, 262: 1, 266: 1, 274: 1, 278: 1, 286: 1, 147: 1, 148: 1, 149: 1, 150: 1, 151: 1, 152: 1, 153: 1, 155: 1, 156: 1, 157: 1, 158: 1, 159: 1, 161: 1, 163: 1, 164: 1, 165: 1, 166: 1, 167: 1, 168: 1, 169: 1, 170: 1, 171: 1, 172: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(k * v for k, v in self.counts.items()), 40063)
if __name__ == "__main__":
    unittest.main()
