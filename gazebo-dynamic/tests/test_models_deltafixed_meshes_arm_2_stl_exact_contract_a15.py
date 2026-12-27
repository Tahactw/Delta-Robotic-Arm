"""Static exact-pin contract models/DeltaFixed/meshes/arm_2.stl (#832)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "arm_2.stl"
EXPECTED_SIZE = 778684
EXPECTED_SHA256 = "3e1d8eec73061de5eeb0b2d59e705d2af35c748833c5af208fc6a31850d732ae"
EXPECTED_HEADER = b'\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00'
def errors(data):
    errs=[]
    if len(data)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(data).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if data[:80]!=EXPECTED_HEADER: errs.append("header differs")
    if len(data)>=84:
        count=struct.unpack("<I",data[80:84])[0]
        if count!=15572: errs.append("triangle count differs")
        if 84+50*count!=len(data): errs.append("size identity differs")
    else: errs.append("truncated header")
    if len(data)>=134 and hashlib.sha256(data[84:134]).hexdigest()!="9a7924bc31dff5e38670a19613af1993d62c32844003d45fe62d67d3e3f27100": errs.append("first triangle differs")
    if len(data)>=50 and hashlib.sha256(data[-50:]).hexdigest()!="94ce5b5066079b4202054810f68ffe178ec3735c05444751dea7cbb338c74b48": errs.append("last triangle differs")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.data=SRC.read_bytes()
    def test_contract(self): self.assertEqual(errors(self.data),[])
    def test_mutations_fail(self):
        for app in [b"Verified canonical.\n","تم التحقق.\n".encode(),b"extra\n",b"\x00"]:
            self.assertTrue(errors(self.data+app),app)
        self.assertTrue(errors(self.data[:-1]))
        self.assertTrue(errors(self.data[84:]+self.data[:84]))
        self.assertTrue(errors(self.data+self.data[84:134]))
        t=bytearray(self.data); t[100]^=1
        self.assertTrue(errors(bytes(t)))
if __name__=="__main__": unittest.main()
