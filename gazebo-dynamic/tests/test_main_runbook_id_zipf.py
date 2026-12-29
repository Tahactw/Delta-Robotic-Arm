"""main.py identifier zipf rank-frequency distribution vs RUNBOOK.md (#4522). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({31: 1, 50: 1, 72: 1, 88: 1, 105: 2, 108: 1, 112: 1, 126: 1, 140: 1, 154: 2, 156: 2, 165: 2, 160: 1, 170: 2, 180: 3, 190: 2, 189: 3, 198: 2, 207: 2, 192: 2, 200: 2, 182: 2, 196: 2, 203: 2, 210: 3, 217: 2, 224: 3, 231: 2, 238: 3, 216: 2, 222: 2, 228: 4, 234: 3, 240: 5, 246: 3, 252: 4, 258: 3, 264: 4, 270: 4, 276: 4, 282: 3, 245: 1, 250: 2, 255: 2, 260: 3, 265: 1, 275: 1, 232: 3, 236: 3, 244: 2, 248: 2, 256: 2, 268: 2, 272: 2, 280: 2, 284: 2, 288: 3, 292: 2, 296: 2, 300: 3, 304: 2, 308: 2, 312: 3, 237: 2, 243: 1, 249: 1, 261: 1, 267: 1, 273: 1, 279: 1, 285: 1, 291: 1, 294: 2, 297: 1, 303: 1, 306: 2, 309: 1, 315: 1, 318: 2, 321: 1, 324: 2, 327: 1, 330: 1, 333: 1, 336: 1, 226: 2, 230: 2, 242: 1, 254: 1, 262: 1, 266: 1, 274: 1, 278: 1, 286: 1, 290: 1, 298: 1, 302: 1, 310: 1, 314: 1, 316: 1, 320: 1, 322: 1, 163: 1, 164: 1, 166: 1, 167: 1, 168: 1, 169: 1, 171: 1, 172: 1, 173: 1, 174: 1, 175: 1, 176: 1, 177: 1, 178: 1, 179: 1, 181: 1, 183: 1, 184: 1, 185: 1, 186: 1, 187: 1, 188: 1, 191: 1, 193: 1, 194: 1, 195: 1, 197: 1, 199: 1, 201: 1, 202: 1, 204: 1, 205: 1, 206: 1, 208: 1, 209: 1, 211: 1, 212: 1, 213: 1, 214: 1, 215: 1, 218: 1, 219: 1, 220: 1, 221: 1, 223: 1, 225: 1, 227: 1, 229: 1, 233: 1, 235: 1, 239: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(k * v for k, v in self.counts.items()), 55868)
if __name__ == "__main__":
    unittest.main()
