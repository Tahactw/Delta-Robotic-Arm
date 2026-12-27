"""Static exact-pin contract octave-pid-a/graphs-A4/delta_export_png.m (#1044)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-a" / "graphs-A4" / "delta_export_png.m"
EXPECTED_SIZE = 2438
EXPECTED_SHA256 = "60329efe3c1eae1809ce738ed27fd6ab60417f83907583389d0fc191e4280a5a"
HEADINGS = ['function delta_export_png (fig, filename)', '  ## delta_export_png - Team A Octave PNG export standard (Agent 4 slice,', '  ## supporting A3 lead on Delta PD/PID response). Formatting only: this', '  ## helper never touches data, gains, or results.', '  ##', '  ## Usage (headless):', '  ##   fig = figure ("visible", "off");', '  ##   plot (t, q_pd, "-", t, q_pid, "--", "linewidth", 1.8);', '  ##   delta_style_axes (gca, "t (s)", "joint angle (rad)", "PD vs PID");', '  ##   legend ("PD", "PID", "location", "best");', '  ##   delta_export_png (fig, "response.png");', '  ##', '  ## Standard: white background, 10x6.25 in at 300 dpi (>=3000x1875 px),', '  ## sans font >=11 pt, no clipped labels (loose bounding box via print).', '  if (nargin != 2 || ! ishandle (fig) || ! ischar (filename))', '    error ("delta_export_png: usage delta_export_png (fig, filename)");', '  endif', '  if (isempty (regexp (filename, \'\\.png$\', "once")))', '    error ("delta_export_png: filename must end in .png");', '  endif', '  set (fig, "color", "white", ...', '       "paperunits", "inches", "papersize", [10, 6.25], ...', '       "paperposition", [0, 0, 10, 6.25]);', '  axes_list = findall (fig, "type", "axes");', '  for i = 1:numel (axes_list)', '    set (axes_list(i), "fontsize", 11, "fontname", "DejaVu Sans", ...', '         "linewidth", 0.8, "box", "on", "tickdir", "out");', '  endfor', '  print (fig, filename, "-dpng", "-r300");', 'endfunction', '', 'function delta_style_axes (ax, xlabel_text, ylabel_text, title_text)', '  ## Apply readable axes formatting; labels must carry units, e.g.', '  ## "t (s)", "joint angle (rad)", "torque (N*m)". PD solid / PID dashed', '  ## (set at plot time) keeps series separable in grayscale print.', '  if (! ishandle (ax))', '    error ("delta_style_axes: ax must be an axes handle");', '  endif', '  ## Wrap long titles: single-line titles >~85 chars clip at figure edges', '  ## (seen on A3 previews, PR #196). Split near the middle at a space.', '  if (ischar (title_text) && length (title_text) > 85 ...', '      && isempty (strfind (title_text, "\\n")))', '    mid = floor (length (title_text) / 2);', '    spaces = strfind (title_text, " ");', '    [~, idx] = min (abs (spaces - mid));', '    cut = spaces(idx);', '    title_text = [title_text(1:cut-1), "\\n", title_text(cut+1:end)];', '  endif', '  xlabel (ax, xlabel_text, "fontsize", 12);', '  ylabel (ax, ylabel_text, "fontsize", 12);', '  title (ax, title_text, "fontsize", 13, "fontweight", "bold");', '  grid (ax, "on");', '  set (ax, "gridalpha", 0.25, "minorgridalpha", 0.12);', 'endfunction']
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
