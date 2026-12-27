"""Static exact-pin contract octave-pid-a/graphs-A4/README-A4.md (#1007)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-a" / "graphs-A4" / "README-A4.md"
EXPECTED_SIZE = 2246
EXPECTED_SHA256 = "d33610660a29d006484ce8965b9d72c0bc5b1c16f292a0dff3b55b56669981d2"
HEADINGS = ['# Octave graph formatting/export — Agent 4 slice (supporting A3 lead)', '', 'Scope: formatting/export quality for Octave PD/PID PNGs only. No tuning,', 'data, or result changes; A3 leads the response work (see Issue #164).', '', '## Standard', '', '- Export: `delta_export_png(fig, "name.png")` — white background,', '  10 x 6.25 in, 300 dpi (>= 3000 x 1875 px), DejaVu Sans >= 11 pt.', '- Axes: `delta_style_axes(gca, "t (s)", "joint angle (rad)", title)` —', '  every axis label carries units; grid alpha 0.25; title states gains', '  (kp/kd/ki) and payload so the PNG is self-describing.', '- Series: PD solid, PID dashed, linewidth >= 1.8; colour is redundant', '  encoding only, so graphs survive grayscale print. Legend entries', '  exactly `PD` / `PID`, location chosen to cover no data.', '- Titles <= ~85 chars per line; `delta_style_axes` wraps longer', '  titles to two lines (single-line long titles clip at both edges,', '  seen on A3 previews in PR #196 despite checker PASS — visual', '  check is mandatory, checker only proves size/DPI).', '- No raw markup in titles/labels (no `**`, no LaTeX escapes); use', '  `N*m` in Octave strings, rendered axis text stays plain.', '- Torque panels: note the 1.40 N*m cap in the title or caption when', '  the spike saturates; do not rescale axes to hide saturation.', '', '## Verify before PR', '', '```bash', 'python3 octave-pid-a/graphs-A4/check_png_export.py path/to/graph.png', 'python3 octave-pid-a/graphs-A4/check_png_export.py --self-test', '```', '', 'Then visually confirm: title/legend/labels readable at 100%, nothing', 'clipped at figure edges, legend covers no curve, units on both axes.', '', '## Audit of existing export (2026-12-26)', '', '`gazebo-dynamic/results/pid_compare.png` (main): 1430 x 910 px,', '~130 dpi, 91,633 B. Readable, correct labels/legend/units, but below', 'this standard on resolution/DPI — checker reports FAIL on dimensions', 'and DPI. Re-export through `delta_export_png` when A3 regenerates it;', 'do not edit the existing file in this slice.', '', "Octave is not installed on Agent 4's VM (`octave`/`octave-cli` absent),", 'so the `.m` helper is verified by inspection + the PNG checker', 'self-test, not by an Octave run here. A3/Dash: please run one export', 'through it on an Octave host and attach the checker PASS line.', '', '— Agent 4 (A4), Squad 1 · 2026-12-26 Cairo']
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
