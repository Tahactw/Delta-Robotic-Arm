"""make_assets.py identifier-trigram distribution vs RUNBOOK.md (#4163). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
class IdTrigrams(unittest.TestCase):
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
            for j in range(len(i) - 2):
                cls.counts[i[j:j + 3]] += 1
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'pro': 6, 'rob': 2, 'obe': 2, 'gra': 2, 'rab': 2, 'mai': 2, 'ain': 2, 'ROO': 4, 'OOT': 4, 'VID': 7, 'IDE': 7, 'DEO': 7, 'OUT': 7, 'dir': 4, 'irn': 2, 'rna': 2, 'nam': 9, 'ame': 9, 'joi': 7, 'oin': 7, 'pat': 19, 'ath': 19, 'out': 3, 'inf': 7, 'nfo': 7, 'dur': 7, 'mom': 4, 'ome': 4, 'men': 4, 'ent': 4, 'nts': 4, 'res': 3, 'es_': 3, 's_p': 3, '_pa': 3, '__n': 1, '_na': 1, 'me_': 1, 'e__': 2, 'run': 4, 'mak': 1, 'ake': 1, 'ked': 1, 'edi': 1, 'irs': 1, 'flo': 1, 'loa': 3, 'oat': 1, 'pri': 3, 'rin': 3, 'int': 3, 'exi': 3, 'xis': 2, 'ist': 3, 'sts': 2, 'ite': 1, 'tem': 1, 'ems': 1, 'sor': 1, 'ort': 1, 'rte': 1, 'ted': 1, 'abs': 1, 'bsp': 1, 'spa': 1, '__f': 1, '_fi': 1, 'fil': 1, 'ile': 1, 'le_': 1, 'sub': 4, 'ubp': 4, 'bpr': 4, 'roc': 4, 'oce': 4, 'ces': 4, 'ess': 4, 'xit': 1, 'get': 2, 'lis': 1, 'std': 2, 'tdi': 1, 'oad': 2, 'ads': 1, 'tdo': 1, 'dou': 1, 'sys': 1, 'ets': 1, 'tsi': 1, 'siz': 1, 'ize': 1, 'jso': 2, 'son': 2, 'min': 1, 'max': 2, 'ope': 1, 'pen': 1}))
    def test_absent_from_doc(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 295)
if __name__ == "__main__":
    unittest.main()
