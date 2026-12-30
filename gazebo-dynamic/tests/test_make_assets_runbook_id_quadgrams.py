"""make_assets.py identifier-quadgram distribution vs RUNBOOK.md (#4253). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
class IdQuadgrams(unittest.TestCase):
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
            for j in range(len(i) - 3):
                cls.counts[i[j:j + 4]] += 1
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'prob': 2, 'robe': 2, 'grab': 2, 'main': 2, 'ROOT': 4, 'VIDE': 7, 'IDEO': 7, 'dirn': 2, 'irna': 2, 'rnam': 2, 'name': 9, 'join': 7, 'path': 19, 'info': 7, 'mome': 4, 'omen': 4, 'ment': 4, 'ents': 4, 'res_': 3, 'es_p': 3, 's_pa': 3, '_pat': 3, '__na': 1, '_nam': 1, 'ame_': 1, 'me__': 1, 'make': 1, 'aked': 1, 'kedi': 1, 'edir': 1, 'dirs': 1, 'floa': 1, 'loat': 1, 'prin': 3, 'rint': 3, 'exis': 2, 'xist': 2, 'ists': 2, 'item': 1, 'tems': 1, 'sort': 1, 'orte': 1, 'rted': 1, 'absp': 1, 'bspa': 1, 'spat': 1, '__fi': 1, '_fil': 1, 'file': 1, 'ile_': 1, 'le__': 1, 'subp': 4, 'ubpr': 4, 'bpro': 4, 'proc': 4, 'roce': 4, 'oces': 4, 'cess': 4, 'exit': 1, 'list': 1, 'istd': 1, 'stdi': 1, 'tdir': 1, 'load': 2, 'oads': 1, 'stdo': 1, 'tdou': 1, 'dout': 1, 'gets': 1, 'etsi': 1, 'tsiz': 1, 'size': 1, 'json': 2, 'open': 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 184)
if __name__ == "__main__":
    unittest.main()
