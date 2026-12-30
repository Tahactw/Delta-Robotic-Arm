"""metrics_report.py identifier anagram-signature distribution vs FILE_MAP.md (#4404). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({'SSaeeirsstt': 7, 'STaeoqrsttu': 3, 'FReeiloprt': 6, '_adeeeprss': 2, '_aaefloprst': 3, 'aeimmrsuz': 3, '_cdeiinoprsstuv': 2, '_aaeefillnyz': 2, '_aacdeiklmprstu': 2, 'aaeegggrt': 3, 'fmt': 14, '_deeenrrttx': 2, '_abdeilprrsu': 2, 'aimn': 2, 'ADEEFIILLMOQRTTTUU__': 3, 'EEOQRRTU_': 3, 'DEEERS_': 2, 'CCELLMNOORSSUU_': 2, 'ACEGIKNRRT_': 2, 'aaacdlsst': 3, 'add': 6, '_cceilmmnnoruu': 4, 'rst': 23, 'APaeegmnrrrstu': 2, 'int': 13, 'ceilmop': 3, 'ACEEGINORS': 3, 'cnotu': 10, 'aemn': 9, '_aabemns': 2, 'mrs': 2, 'amx': 10, '_aabmsx': 2, 'clmnou': 22, 'aelmpss': 2, '_aaadeelmprsssttu': 2, '_aaceeinnoprrstttu': 2, '_aabekps': 2, 'ahpt': 26, 'dees': 5, 'orsw': 10, '_adinorstu': 3, '_eiilmoqrttu': 9, 'aflot': 22, '_celmnooqrstuu': 9, '__beijnooqrttuy': 3, '_eooqrrstuw': 10, '__aadeeooqrrrsstttuuw': 5, '__aaceeeinnoopqrrrsttttuu': 3, '__aabeekopqrstu': 3, '_ccellmnoorsuu': 4, '_ceilnorstuu': 3, 'celorsu': 10, 'acgiknrt': 4, '_acdeiilllnsv': 5, '_acdefiloptu': 5, 'aginnrsw': 11, 'achmt': 13, 'Oailnopt': 18, 'arw': 11, 'ettx': 3, 'aelsuv': 25, 'inpstu': 4, 'dfnou': 5, '_cdiiprrst': 2, 'aenprt': 2, 'aacddeinst': 2, 'cdeiorrty': 3, 'ilst': 16, 'Paht': 13, 'eoprrt': 66, 'clmnosu': 5, '_ceilmmnotu': 3, '_ccceehiloorsu': 3, '_accgiklmnnorstu': 3, 'eoprrst': 14, 'eens': 4, 'einquu': 8, 'aadersttu': 6, '_ccelnoorstuu': 4, '_aceelmnorsu': 3, '_acelmorsux': 3, 'cdit': 5, 'aeluv': 15, 'dgiist': 2, 'eilns': 20, 'ammrsuy': 10, 'aeprrs': 5, 'aaegprrs': 2, 'agrv': 3, 'agrs': 6, 'ahpst': 3, 'jnos': 2, '____aemn': 1, 'er': 6, 'defil': 5, 'acehrs': 1, 'bcejot': 2, 'iprst': 5, 'EVaelorrru': 3, 'eln': 6, 'eimt': 6, 'EOSorrr': 3, 'est': 1, 'adeefilmns': 4, 'orw': 6, 'entx': 2, 'eimst': 6, 'deorst': 5, 'dehhlorst': 3, '__aeeijlnoprstuv': 3, 'aekps': 4, 'intu': 6, 'degist': 4, 'r': 18, 'msu': 9, 'aginnrw': 2, 'adenpp': 33, 'ijno': 1, '_aaddegmnrtu': 3, '_aaegprrss': 1, 'aadlopy': 2, 'all': 1, 'ESeimsttxy': 1, 'efiiinst': 1, 'Sceeenqu': 4, 'deelorsv': 4, 'eelorsv': 2, '_diirs': 2, 'acehmst': 7, '_efiils': 4, 'adehln': 2, 'adeerr': 3, 'c': 13, '_aelorsuvw': 4, 'aekp': 4, 'acels': 2, 'deeghistx': 1, 'ijnot': 6, 'inprt': 5, 'gopru': 2, 'ahmt': 2, 'qrst': 1, 'adeenprsux': 1, 'cdw': 2, 'enop': 1, 'DRacdeeirt': 1, 'egt': 2, 'v': 18, 'elorw': 2, 'asstt': 5, 'Iabeelrt': 1, 'derrst': 3, 'dmpsu': 1, 'abelostu': 1, '____efil': 1, 'bglo': 3, 'csv': 1, 'imn': 1, 'any': 1, 'abs': 6, '256ahs': 1, 'ssy': 3, 'acdist': 1, 'eky': 4, 'cex': 1, 'abhhils': 1, '_abdeersty': 1, 'p': 2, '_bdegllmoou': 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
