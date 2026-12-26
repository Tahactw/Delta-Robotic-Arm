"""Static contract test for make_graphs_A17.m (Delta #375). Read-only.
Agent 16, 2026-12-26 EET (Cairo)."""
import pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
M = ROOT/"octave-pid-b"/"graphs-A17"/"make_graphs_A17.m"
R = ROOT/"octave-pid-b"/"graphs-A17"/"README-A17.md"
def _m(): return M.read_text(encoding="utf-8",errors="replace")
def _r(): return R.read_text(encoding="utf-8",errors="replace")
def test_source():
    m=_m(); assert "pid_compare.csv" in m and "mfilename('fullpath')" in m
    assert "assert(~isempty(csv_path), 'pid_compare.csv not found')" in m
    for s in ["ki=0","ki=1.2","kp=8","kd=0.55","1.40"]: assert s in m
def test_cases_metrics():
    m=_m()
    for c in ["'PD 0kg'","'PD 0.05kg'","'PID 0kg'","'PID 0.05kg'"]: assert c in m
    assert "size(data, 1) == 4" in m
    for s in ["'Overshoot (%)', 1","'Settling time (s)', 2","'Steady-state error (mrad)', 3","'RMS error (mrad)', 4","'RMS torque (N*m)', 6"]: assert s in m
def test_headless_not_measured():
    m,r=_m(),_r()
    assert "octave --no-gui" in m and "figure('visible', 'off')" in m and "-dpngcairo" in m
    assert "NOT MEASURED" in m and "not measured" in r
    for f in ["bench_01_overshoot_pct.png","bench_02_settling_time_s.png","bench_03_steady-state_error_mrad.png","bench_04_rms_error_mrad.png","bench_05_rms_torque_nm.png"]: assert f in r
if __name__=="__main__":
    test_source();test_cases_metrics();test_headless_not_measured();print("PASS make_graphs contract")
