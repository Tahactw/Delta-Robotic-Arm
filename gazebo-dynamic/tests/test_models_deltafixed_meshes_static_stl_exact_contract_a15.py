"""Static exact-pin contract models/DeltaFixed/meshes/static.stl (#860)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "static.stl"
EXPECTED_SIZE = 5678334
EXPECTED_SHA256 = "a6d93fc459666d45edc36129cbdec6d9d37085faa3bc19687975b7e6ca89c9e3"
EXPECTED_HEADER = b'\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00'
def errors(data):
    errs=[]
    if len(data)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(data).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if data[:80]!=EXPECTED_HEADER: errs.append("header differs")
    if len(data)>=84:
        count=struct.unpack("<I",data[80:84])[0]
        if count!=113565: errs.append("triangle count differs")
        if 84+50*count!=len(data): errs.append("size identity differs")
    else: errs.append("truncated header")
    if len(data)>=134 and hashlib.sha256(data[84:134]).hexdigest()!="17a93f3725c49f71dab39cac8451ef70d669455bbfb3cf6e967001932c56e603": errs.append("first triangle differs")
    if len(data)>=50 and hashlib.sha256(data[-50:]).hexdigest()!="774973f376f853d3a949f3ce664516fbfb66d8f1c81df990492c3633f60db879": errs.append("last triangle differs")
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
