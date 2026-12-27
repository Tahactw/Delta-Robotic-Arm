"""Static exact-pin contract models/DeltaFixed/meshes/arm_3.stl (#839)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "arm_3.stl"
EXPECTED_SIZE = 778684
EXPECTED_SHA256 = "ae5d1ecc4a4243475c23d515daf9a76ee5a15fada6d476bb8177a4a229f1f416"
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
    if len(data)>=134 and hashlib.sha256(data[84:134]).hexdigest()!="0f73f5f7fc939b403b6392422bebce73e757c1651cbb1891e3b6982878911dd0": errs.append("first triangle differs")
    if len(data)>=50 and hashlib.sha256(data[-50:]).hexdigest()!="e7da66eb0d3d76bd03b68f59efa16c7152a638342145d93f7dda851f50d0e6df": errs.append("last triangle differs")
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
