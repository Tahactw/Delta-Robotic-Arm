"""Static exact-pin contract models/DeltaFixed/meshes/rod_3_1.stl (#856)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "rod_3_1.stl"
EXPECTED_SIZE = 155684
EXPECTED_SHA256 = "11d65ac69d9f2b0367b097c8d3cfc066c258d2a37b32182d117ea8dce010ef2a"
EXPECTED_HEADER = b'\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00'
def errors(data):
    errs=[]
    if len(data)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(data).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if data[:80]!=EXPECTED_HEADER: errs.append("header differs")
    if len(data)>=84:
        count=struct.unpack("<I",data[80:84])[0]
        if count!=3112: errs.append("triangle count differs")
        if 84+50*count!=len(data): errs.append("size identity differs")
    else: errs.append("truncated header")
    if len(data)>=134 and hashlib.sha256(data[84:134]).hexdigest()!="7cdc8c5556b38f6d784fbb0f4bd0ab2f683d8f0a8eef18b03b682850b84c6df1": errs.append("first triangle differs")
    if len(data)>=50 and hashlib.sha256(data[-50:]).hexdigest()!="8a3f5c9bc2020e294844da4727199a158be6676bbc31c618c63c45aa16525ee4": errs.append("last triangle differs")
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
