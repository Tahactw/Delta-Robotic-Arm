"""Static exact-pin contract gazebo-dynamic/README.md (#556)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "README.md"
EXPECTED_SIZE = 6679
EXPECTED_SHA256 = "6332123f8c2a4fbcda5d5d9b83c27522eda53747ed08f3d706e7f301e9deb758"
HEADINGS = ['# Delta Robot — Gazebo Dynamic Pick & Place', '## Honest limits', '## Run (Ubuntu 24.04)', '## Visuals / HUD / assets (issue #8, Agent 5)', '## Vision module (issue #4)', '## Throughput / payload scenarios (issue #6)', '## Vision realism (#55)']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=[ln for ln in text.splitlines() if ln.startswith("#")]
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
