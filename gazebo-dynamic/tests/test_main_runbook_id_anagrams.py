"""main.py identifier anagram-signature distribution vs RUNBOOK.md (#4402). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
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
        self.assertEqual(self.counts, Counter({'cdeett': 1, '_adeiinopstuv': 3, '_bcgim': 4, '_bceops': 2, '_aeehpsst': 2, 'epst': 6, '_denqs': 5, 'cinostu': 3, 'belt': 14, '_adeeeelmrrtty': 2, 'cdeorr': 5, 'emov': 7, 'dellw': 4, '_eeilrrsttuw': 2, 'ap': 10, 'agrs': 31, '_env': 5, 'CS': 18, 'AEIIILMNORSSV_': 3, '__aaeefilmmrrs': 3, 'HSV_': 5, 'acekrrt': 4, 'ceimrst': 3, '__accehiinosv': 4, 'aefmrs': 10, 'bc': 2, 'deno': 9, 'eopss': 4, '_bpqu': 2, '_bpsu': 2, '_bbelptu': 2, '_abehppsu': 2, '__aaehlpsst': 3, 'cfg': 3, 'eerrsv': 2, 'DT': 2, 'CHKNU': 2, '_imst': 25, 'ACEILLMNOORRST_': 3, '_aacorttu': 3, '___alqstt': 4, 'eirrtw': 6, '__aaeflmrstt': 3, 'dhu': 1, '_acefmnortu': 3, 'eeelmrtty': 7, 'EHMO': 4, 'BOX': 2, 'cnostu': 24, 'eenstv': 3, 'cdeikp': 1, '_': 3, 'ops': 21, '_bcdeiux': 6, 'cloors': 10, '_aefmno': 3, '_enorrrru': 6, 'einrst': 1, 'APaeegmnrrrstu': 1, '_aaddegmnrtu': 8, '_aaegprrss': 1, 'cdit': 4, 'einnorv': 3, 'dees': 6, 'bcesu': 7, 'Saceinor': 1, '_bdeeelpst': 1, '_aimmsx': 4, '_aeiiilmnorssv': 1, '_clnoors': 2, 'aefmr': 9, 'Tacekrr': 1, 'MRceinrstu': 1, 'dest': 7, 'eky': 2, 'Ndeo': 1, 'bbceirssu': 4, 'Iaegm': 3, 'gms': 6, 'p': 15, 'eops': 1, 'PV_eos': 1, 'adeeirstv': 4, '3Vcdeort': 2, 'MSgginrst': 4, 'Dbelou': 2, 'assttu': 11, 'CSeefginorrv': 1, '__deeffilsst': 1, 'Seerrv': 1, 'n': 3, '_aceillmnoorrst': 1, 'm': 14, 'q': 7, 'aemn': 3, 'aadt': 4, 'v': 4, 'f': 12, 'atu': 3, 'clo': 3, '_astu': 2, '_clos': 2, '_cdhnostuu': 2, 'aarry': 3, 'c': 11, '0p': 2, '1p': 4, 'amvx': 7, 'egs': 4, 'T': 6, '0t': 6, 'dfirt': 3, 'est': 1, 'aegnr': 2, 'copy': 4, 'eorrr': 2, 'afiln': 4, 'i': 6, 'ers': 4, 'Eceinoptx': 2, 'fhlsu': 1, '_eitx': 1, 'ahpt': 3, 'adeimnr': 2, '____efil': 1, 'aaegprrs': 1, 'int': 6, 'aflot': 9, 'os': 8, 'rst': 3, '_cdmos': 3, '__aeiimmmstx': 1, 'd': 14, '_adellst': 2, '_acelmnsty': 2, '_cddeeeimttt': 1, 'adeptu': 2, '_aaddefmr': 1, 'a': 2, 'nru': 1, 'AMacdeloorttu': 1, 'ik': 1, 'dt': 2, 'x': 9, 'y': 7, 'z': 5, 'bhilpsu': 4, 'aprst': 3, '_deinoov': 1, 'einst': 6, 'aceeglnrt': 3, 'Tepttux': 6, 'EEEFHHILMNOPRSSTXY__': 6, 'ijno': 1, 'np': 10, '_acdeeelpss': 2, 'PSaeeghmntt': 1, '_adeimnoortuv': 1, 'eghlnt': 1, 'acfr': 2, 'aaarrsy': 5, 'mn': 4, 'adeikmrs': 2, 'fh': 7, 'inprt': 3, 'aegrtt': 13, '_eelstv': 7, 'cloor': 14, 'ix': 3, 'iy': 5, 'acdekst': 3, 'aeeelrs': 1, 'dosttu': 1, 'ssy': 2, 'egt': 4, 'ilst': 1, 'r': 2, 'di': 2, '__aaaaceeillmmpprrsy': 1, 'aeehprs': 1, 'eghhit': 1, 'dhitw': 1, 'eilns': 2, 'ilpst': 1, 'amx': 3, 'eeirsz': 2, '2cv': 22, 'VWdeeiiorrt': 1, 'deiov': 2, 'eirtw': 1, 'ACELPZ_': 1, 'eimst': 2, 'imn': 2, '_elv': 1, '_acc': 1, 'at': 1, '_agkmss': 1, '_eimsz': 2, 'enop': 2, 'dmpu': 1, 'dmpsu': 1, 'adenpp': 1, '_acprrty': 2, '_acelppt': 2, '_ilnoopsstt': 1, '_cdeett': 1, 'iinoopst': 3, 'eeks': 2, 'eiillnpsst': 1, 'cceilr': 1, 'VW_ccdeefiioorrrtu': 1, 'adinortu': 1, 'bx': 2, 'by': 2, 'msu': 3, 'ammrsuy': 1, 'jnos': 2, '_aceeeglrsttt': 1, 'eln': 4, 'LOSTXY_': 1, '____aemn': 1, 'cex': 2, 'AEGHNRSSV_': 1, 'befffmorru': 1, '8intu': 1, 'Ccloortv': 1, '2BBCGGLOORRR_': 1, 'abs': 5, '_bceenorstx': 1, 'aelsuv': 3, 'dnoru': 1, 'iprst': 1, 'eppru': 1, 'bloo': 1, 'epty': 1, 'ellt': 1, 'cddeeo': 1, '__adeefiimrvxz': 1, 'ader': 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
