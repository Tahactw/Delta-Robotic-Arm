"""Static exact-pin contract octave-pid-b/graphs-A17/make_graphs_A17.m (#611)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-b" / "graphs-A17" / "make_graphs_A17.m"
EXPECTED_SIZE = 2381
EXPECTED_SHA256 = "4fcc9819266bd3f7549c8341b20d97caed2388bd37369f36559ce175d6f4fc16"
HEADINGS = ['% make_graphs_A17.m -- PD/PID bench summary graphs (Issue #187, Agent 17)', '% Source data ONLY: gazebo-dynamic/results/pid_compare.csv', '% (deterministic single-joint step bench, scripts/pid_compare.py;', '%  PD = ki=0, PID = ki=1.2, kp=8, kd=0.55, cap 1.40 N*m).', '% No Gazebo PD/PID time series exists in repo: time response is', '% NOT MEASURED and is not plotted. Summary metrics only.', '% Run (A15 sole Octave runner): octave --no-gui make_graphs_A17.m', '% from repo root or this directory; outputs PNGs beside this script.', '', "script_dir = fileparts(mfilename('fullpath'));", 'if isempty(script_dir), script_dir = pwd; end', "candidates = {fullfile(script_dir, '..', '..', 'gazebo-dynamic', ...", "                       'results', 'pid_compare.csv'), ...", "              fullfile(pwd, 'gazebo-dynamic', 'results', 'pid_compare.csv')};", "csv_path = '';", 'for i = 1:numel(candidates)', "  if exist(candidates{i}, 'file'), csv_path = candidates{i}; break; end", 'end', "assert(~isempty(csv_path), 'pid_compare.csv not found');", '', "fid = fopen(csv_path, 'r');", 'header = fgetl(fid);', 'rows = {};', 'while true', '  line = fgetl(fid);', '  if ~ischar(line), break; end', '  if isempty(strtrim(line)), continue; end', "  rows(end+1, :) = strsplit(line, ',');", 'end', 'fclose(fid);', '% columns: case,overshoot_pct,settling_s,ss_error_mrad,rms_error_mrad,', '%          peak_torque_nm,rms_torque_nm,saturation_pct', "labels = {'PD 0kg','PD 0.05kg','PID 0kg','PID 0.05kg'}; % short labels; full case names in pid_compare.csv", 'data = str2double(rows(:, 2:end));', "assert(size(data, 1) == 4, 'expected 4 bench cases');", '', "metrics = {'Overshoot (%)', 1; 'Settling time (s)', 2; ...", "           'Steady-state error (mrad)', 3; 'RMS error (mrad)', 4; ...", "           'RMS torque (N*m)', 6};", 'for k = 1:size(metrics, 1)', "  figure('visible', 'off');", '  bar(data(:, metrics{k, 2}));', "  set(gca, 'xtick', 1:4, 'xticklabel', labels);", '  ylabel(metrics{k, 1});', "  title(sprintf('PD vs PID bench: %s', metrics{k, 1}), 'fontsize', 10); % source: pid_compare.csv (see README)", '  grid on;', "  out = fullfile(script_dir, sprintf('bench_%02d_%s.png', k, ...", "                 lower(strrep(strrep(metrics{k,1}, ' ', '_'), '(', ''))));", "  out = strrep(out, ')', ''); out = strrep(out, '*', ''); out = strrep(out, '%', 'pct');", "  print(out, '-dpngcairo', '-r150'); % pngcairo: no Ghostscript needed", "  printf('wrote %s\\n', out);", 'end', "printf('done: summary metrics only; time response NOT MEASURED\\n');"]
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
