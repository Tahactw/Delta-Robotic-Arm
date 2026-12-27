"""Static exact-pin contract pickplace/plugin/libPickPlace.so (#1157)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "plugin" / "libPickPlace.so"
EXPECTED_SIZE = 437704
EXPECTED_SHA256 = "b1de7ae9d32e331ddff59548a878c76513ffc74e5534c8dd4040356890178947"
HEADER = b'\x7fELF\x02\x01\x01\x03\x00\x00\x00\x00\x00\x00\x00\x00\x03\x00>\x00\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00@\x00\x00\x00\x00\x00\x00\x00\xc8\xa5\x06\x00\x00\x00\x00\x00\x00\x00\x00\x00@\x008\x00\x0b\x00@\x00 \x00\x1f\x00'
FIELDS = (3, 62, 1, 0, 64, 435656, 0, 64, 56, 11, 64, 32, 31)
def errors(raw):
    errs=[]
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if raw[:64]!=HEADER: errs.append("ELF header differs")
    if len(raw)<64 or struct.unpack("<HHIQQQIHHHHHH",raw[16:64])!=FIELDS: errs.append("ELF fields differ")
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
