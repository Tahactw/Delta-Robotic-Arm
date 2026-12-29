"""make_assets.py identifier consonant-cluster distribution vs RUNBOOK.md (#4373). Static."""
import ast, re, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({'pr': 5, 'b': 4, 'gr': 2, 'm': 23, 'n': 24, 'R': 4, 'T': 11, 'V': 7, 'D': 7, 'd': 12, 'rn': 2, 'j': 7, 'p': 19, 'th': 19, 't': 12, 'nf': 7, 'r': 15, 'nts': 4, 's': 23, 'f': 4, 'k': 1, 'rs': 1, 'fl': 1, 'nt': 3, 'x': 5, 'sts': 2, 'v': 4, 'ms': 1, 'rt': 1, 'bsp': 1, 'l': 4, 'bpr': 4, 'c': 4, 'ss': 4, 'g': 2, 'std': 2, 'ds': 1, 'sys': 1, 'ts': 1, 'z': 1, 'js': 2}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 257)
if __name__ == "__main__":
    unittest.main()
