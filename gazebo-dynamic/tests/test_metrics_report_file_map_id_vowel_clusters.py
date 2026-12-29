"""metrics_report.py identifier vowel-cluster distribution vs FILE_MAP.md (#4344). Static."""
import ast, re, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({'e': 406, 'ie': 16, 'a': 402, 'o': 292, 'ue': 104, 'i': 216, 'ee': 11, 'oa': 27, 'u': 166, 'ui': 2, 'ai': 2, 'E': 22, 'AU': 3, 'O': 34, 'UE': 6, 'I': 12, 'EE': 2, 'U': 4, 'A': 7, 'ou': 21, 'ea': 27, 'io': 26, 'oi': 16, 'ueE': 3}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1827)
if __name__ == "__main__":
    unittest.main()
