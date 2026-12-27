"""Static exact-pin contract models/Delta/meshes/Shaft.stl (#822)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "Delta" / "meshes" / "Shaft.stl"
EXPECTED_SIZE = 20684
EXPECTED_SHA256 = "86b8f3339d6ec53fa48245accf8dfc812999dfe11ffd27b36da501f78b4aa370"
def errors(data):
    errs=[]
    if len(data)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(data).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if not data.startswith(b"STLB ATF 15.17.0.0"): errs.append("header differs")
    if len(data)>=84:
        count=struct.unpack("<I",data[80:84])[0]
        if count!=412: errs.append("triangle count differs")
        if 84+50*count!=len(data): errs.append("size identity differs")
    else: errs.append("truncated header")
    if len(data)>=134 and hashlib.sha256(data[84:134]).hexdigest()!="8ec26213bee906b857858374f755608f20ec682a940bd4b01468dad513cad51a": errs.append("first triangle differs")
    if len(data)>=50 and hashlib.sha256(data[-50:]).hexdigest()!="821d0d93ab93a4c85dfdc1227fd481ba8b553276859de28eb70edf90d3920687": errs.append("last triangle differs")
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
