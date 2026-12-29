"""main.py identifier vowel-cluster distribution vs RUNBOOK.md (#4342). Static."""
import ast, re, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
class IdVowelClusters(unittest.TestCase):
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
            for m in re.findall(r"[aeiouAEIOU]+", i):
                cls.counts[m] += 1
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'e': 384, 'u': 87, 'a': 267, 'i': 169, 'io': 19, 'o': 162, 'ea': 10, 'I': 18, 'IO': 3, 'EA': 6, 'U': 2, 'O': 21, 'ua': 4, 'ou': 34, 'E': 26, 'A': 4, 'ee': 11, 'au': 5, 'oa': 9, 'eo': 5, 'oi': 2, 'ei': 1, 'ui': 1, 'ue': 3, 'oo': 1, 'ie': 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1255)
if __name__ == "__main__":
    unittest.main()
