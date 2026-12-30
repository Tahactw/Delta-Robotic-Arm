"""make_assets.py identifier anagram-signature distribution vs RUNBOOK.md (#4403). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
class IdAnagrams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter("".join(sorted(i)) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'beopr': 2, 'abgr': 2, 'aimn': 2, 'OORT': 4, 'DEIOV': 7, 'OTU': 7, 'adeimnr': 2, 'ijno': 7, 'ahpt': 15, 'otu': 2, 't': 5, 'aemn': 6, 'fino': 7, 'dru': 7, 'emmnost': 4, '_aehprst': 3, 'f': 3, '____aemn': 1, 'nru': 4, 'adeikmrs': 1, 'aflot': 1, 'inprt': 3, 'eisstx': 2, 'ev': 4, 'eimst': 1, 'deorst': 1, 'os': 15, 'aabhpst': 1, '____efil': 1, 'bceoprsssu': 4, 'eitx': 1, 'egt': 1, 'diilrst': 1, 'adlos': 1, 'dosttu': 1, 'ssy': 1, 'eegistz': 1, 'jnos': 2, 'adlo': 1, 'imn': 1, 'amx': 2, 'enop': 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
