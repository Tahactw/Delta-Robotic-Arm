"""Static exact-pin contract octave-pid-b/graphs-A17/bench_03_steady-state_error_mrad.png (#617)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-b" / "graphs-A17" / "bench_03_steady-state_error_mrad.png"
EXPECTED_SIZE = 16585
EXPECTED_SHA256 = "be81aaedc3502390190c36b58c2f880b7430a2c3040b5c45a274b788a2346d13"
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
IHDR = (418, 314, 8, 2, 0, 0, 0)
def errors(raw):
    errs=[]
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if raw[:8]!=PNG_SIGNATURE: errs.append("PNG signature differs")
    if len(raw)<29 or raw[12:16]!=b"IHDR": errs.append("IHDR missing")
    else:
        ihdr=struct.unpack(">II",raw[16:24])+tuple(raw[24:29])
        if ihdr!=IHDR: errs.append(f"IHDR: {ihdr}")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.raw=SRC.read_bytes()
    def test_contract(self): self.assertEqual(errors(self.raw),[])
    def test_mutations_fail(self):
        for app in [b"Verified canonical.\n","\u062a\u0645 \u0627\u0644\u062a\u062d\u0642\u0642.\n".encode(),b"extra line\n"]:
            self.assertTrue(errors(self.raw+app),app)
        self.assertTrue(errors(self.raw[1:]))
        self.assertTrue(errors(self.raw[8:]+self.raw[:8]))
        self.assertTrue(errors(self.raw+self.raw[:8]))
        t=bytearray(self.raw); t[-1]^=1
        self.assertTrue(errors(bytes(t)))
        t=bytearray(self.raw); t[16]^=1
        self.assertTrue(errors(bytes(t)))
if __name__=="__main__": unittest.main()
