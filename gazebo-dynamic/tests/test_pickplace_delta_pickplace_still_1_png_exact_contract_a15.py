"""Static exact-pin contract pickplace/delta_pickplace_still_1.png (#1119)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "delta_pickplace_still_1.png"
EXPECTED_SIZE = 412593
EXPECTED_SHA256 = "4386b3dd82238aced5aa9bc5aee747e728ecce99be86a86b7b7e4dfb86246cfe"
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
IHDR = (1280, 720, 8, 2, 0, 0, 0)
CHUNKS = [('IHDR', 13), ('pHYs', 9), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 4096), ('IDAT', 1715), ('IEND', 0)]
def errors(raw):
    errs=[]
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if raw[:8]!=PNG_SIGNATURE: errs.append("PNG signature differs")
    if len(raw)<29 or raw[12:16]!=b"IHDR": errs.append("IHDR missing")
    else:
        ihdr=struct.unpack(">II",raw[16:24])+tuple(raw[24:29])
        if ihdr!=IHDR: errs.append(f"IHDR: {ihdr}")
    got=[]; i=8
    while i+8<=len(raw):
        ln=struct.unpack(">I",raw[i:i+4])[0]
        try: got.append((raw[i+4:i+8].decode(),ln))
        except Exception: break
        i+=12+ln
    if got!=CHUNKS: errs.append(f"chunks: {got}")
    if not CHUNKS or CHUNKS[-1][0]!="IEND": errs.append("IEND")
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
