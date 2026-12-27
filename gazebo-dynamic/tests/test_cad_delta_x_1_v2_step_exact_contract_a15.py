"""Static exact-pin contract cad/Delta_X_1_-_v2.STEP (#1161)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "cad" / "Delta_X_1_-_v2.STEP"
EXPECTED_SIZE = 15335695
EXPECTED_SHA256 = "5e25d52d7b5d601a29b5b3664689ab95f85a9c51ad7e7f7f3a159bb7e68b2760"
HEADER = [b'ISO-10303-21;', b'HEADER;', b"FILE_DESCRIPTION (( 'STEP AP214' ),", b"    '1' );", b"FILE_NAME ('Delta X 1.STEP',", b"    '2022-04-01T03:08:31',", b"    ( '' ),", b"    ( '' ),"]
FIELDS = (186148, [b"#171545 = NEXT_ASSEMBLY_USAGE_OCCURRENCE ( 'NAUO234', ' ', ' ', #104611, #87607, $ ) ;", b'ENDSEC;', b'END-ISO-10303-21;'])
def errors(raw):
    errs=[]
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if raw.splitlines()[:8]!=HEADER: errs.append("STEP header differs")
    ls=raw.splitlines()
    if (len(ls),ls[-3:])!=FIELDS: errs.append("STEP line count/tail differs")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.data=SRC.read_bytes()
    def test_contract(self): self.assertEqual(errors(self.data),[])
    def test_mutations_fail(self):
        for app in [b"Verified canonical.\n","تم التحقق.\n".encode(),b"extra\n",b"\x00"]:
            self.assertTrue(errors(self.data+app),app)
        self.assertTrue(errors(self.data[:-1]))
        self.assertTrue(errors(self.data[64:]+self.data[:64]))
        self.assertTrue(errors(self.data+self.data[:64]))
        t=bytearray(self.data); t[100]^=1
        self.assertTrue(errors(bytes(t)))
if __name__=="__main__": unittest.main()
