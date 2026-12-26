"""Static exact-pin contract gazebo-dynamic/results/pid_pd/pid_vs_pd.md (#558)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "results" / "pid_pd" / "pid_vs_pd.md"
EXPECTED_SIZE = 554
EXPECTED_SHA256 = "b867a497ea0ed1908fca6d642713b8696a68df37af0e0cb8d128a24382fe9520"
TITLE = 'PID vs PD — ANALYTIC step 0.2 rad, disturbance 0.1 N*m, kp=8.0 kd=0.55 cap=1.4 — not Gazebo-measured'
ROWS = ['', '| metric | PID (ki=1.2) | PD (ki=0) |', '|---|---|---|', '| error RMS (rad) | 0.025006 | 0.026582 |', '| error mean |e| (rad) | 0.013317 | 0.01696 |', '| error max |e| (rad) | 0.2 | 0.2 |', '| final error (rad) | 0.008 | 0.0125 |', '| settling time 2% (s) | n/a | n/a |', '| overshoot (%) | 0 | 0 |', '| torque RMS (N*m) | 0.10888 | 0.10884 |', '| torque peak (N*m) | 1.4 | 1.4 |', '| integral |tau| (N*m*s) | 0.30319 | 0.3031 |', '| saturation (% samples) | 0.033322 | 0.033322 |']
HEADINGS = ['PID vs PD — ANALYTIC step 0.2 rad, disturbance 0.1 N*m, kp=8.0 kd=0.55 cap=1.4 — not Gazebo-measured', '', '| metric | PID (ki=1.2) | PD (ki=0) |', '|---|---|---|', '| error RMS (rad) | 0.025006 | 0.026582 |', '| error mean |e| (rad) | 0.013317 | 0.01696 |', '| error max |e| (rad) | 0.2 | 0.2 |', '| final error (rad) | 0.008 | 0.0125 |', '| settling time 2% (s) | n/a | n/a |', '| overshoot (%) | 0 | 0 |', '| torque RMS (N*m) | 0.10888 | 0.10884 |', '| torque peak (N*m) | 1.4 | 1.4 |', '| integral |tau| (N*m*s) | 0.30319 | 0.3031 |', '| saturation (% samples) | 0.033322 | 0.033322 |']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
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
