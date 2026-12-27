"""Static exact-pin contract pickplace/models/DeltaFixed/meshes/rod_2_1.obj (#898)."""
import hashlib, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "models" / "DeltaFixed" / "meshes" / "rod_2_1.obj"
EXPECTED_SIZE = 681281
EXPECTED_SHA256 = "00c25093fb7cca01b3db2e320b2428fcafa215f0ed0fb1618c4b578512b428ac"
def errors(data):
    errs=[]
    if len(data)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(data).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    try: lines=data.decode().splitlines()
    except UnicodeDecodeError: return errs+["not utf-8 text"]
    if len(lines)!=21991: errs.append("line count differs")
    counts=Counter(l.split(" ",1)[0] if l else "" for l in lines)
    if dict(counts)!={'#': 1, 'v': 6263, 'vn': 6263, 'f': 9464}: errs.append("record counts differ")
    if not lines or lines[0]!='# Delta Robot link mesh, STEP per-component tessellation (fine 0.6mm/0.25rad), smooth normals crease 45deg': errs.append("first line differs")
    if not lines or lines[-1]!='f 4489//4489 4521//4521 4577//4577': errs.append("last line differs")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.data=SRC.read_bytes()
    def test_contract(self): self.assertEqual(errors(self.data),[])
    def test_mutations_fail(self):
        for app in [b"Verified canonical.\n","تم التحقق.\n".encode(),b"extra\n",b"\x00"]:
            self.assertTrue(errors(self.data+app),app)
        self.assertTrue(errors(self.data[:-1]))
        ls=self.data.splitlines(keepends=True)
        self.assertTrue(errors(b"".join(ls[1:]+ls[:1])))
        self.assertTrue(errors(self.data+ls[0]))
        t=bytearray(self.data); t[200]=ord("9") if t[200]!=ord("9") else ord("8")
        self.assertTrue(errors(bytes(t)))
if __name__=="__main__": unittest.main()
