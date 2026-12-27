"""Static exact-pin contract octave-pid-a/graphs-A3/pid_pd_preview.mp4 (#1117)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-a" / "graphs-A3" / "pid_pd_preview.mp4"
EXPECTED_SIZE = 209495
EXPECTED_SHA256 = "4317532fbf3535e30d0af603d677fdb21fb48d13772336bc7e92fc3fb5707d02"
HEADER = b'\x00\x00\x00 ftypisom\x00\x00\x02\x00isomiso2avc1mp41'
BOXES = [('ftyp', 32), ('free', 8), ('mdat', 203251), ('moov', 6204)]
def errors(raw):
    errs=[]
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if raw[:len(HEADER)]!=HEADER: errs.append("ftyp header differs")
    got=[]; i=0
    while i+8<=len(raw):
        ln=struct.unpack(">I",raw[i:i+4])[0]
        if ln==0: ln=len(raw)-i
        if ln<8 or i+ln>len(raw): errs.append("box overrun"); break
        got.append((raw[i+4:i+8].decode("latin1"),ln)); i+=ln
    if got!=BOXES: errs.append(f"boxes: {got}")
    if i!=len(raw): errs.append("trailing bytes differ")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.data=SRC.read_bytes()
    def test_contract(self): self.assertEqual(errors(self.data),[])
    def test_mutations_fail(self):
        for app in [b"Verified canonical.\n","تم التحقق.\n".encode(),b"extra\n",b"\x00"]:
            self.assertTrue(errors(self.data+app),app)
        self.assertTrue(errors(self.data[:-1]))
        self.assertTrue(errors(self.data[8:]+self.data[:8]))
        self.assertTrue(errors(self.data+self.data[:16]))
        t=bytearray(self.data); t[100]^=1
        self.assertTrue(errors(bytes(t)))
if __name__=="__main__": unittest.main()
