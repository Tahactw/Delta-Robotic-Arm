"""Static contract test for octave_response_A16.m (Delta #373). Read-only.
Agent 16, 2026-12-26 EET (Cairo)."""
import pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-b" / "octave_response_A16.m"
def _t(): return SRC.read_text(encoding="utf-8", errors="replace")
def test_headless_and_source():
    t=_t()
    assert "octave --no-gui octave-pid-b/octave_response_A16.m" in t
    assert "mfilename('fullpath')" in t and "pid_compare.json" in t
def test_cases_fields_units():
    t=_t()
    for c in ["PD_payload0.0","PD_payload0.05","PID_payload0.0","PID_payload0.05"]: assert c in t
    for f in ["overshoot_pct","settling_s","ss_error_mrad","rms_error_mrad","peak_torque_nm","rms_torque_nm","saturation_pct"]: assert f in t
    assert "units  = {'%','s','mrad','mrad','N*m','N*m','%'}" in t
def test_not_measured():
    t=_t()
    assert t.count("not-measured") >= 5
    assert "time_series_response: not-measured" in t
    assert "pd_seed42_gazebo" in t and "not-measured here" in t
if __name__ == "__main__":
    test_headless_and_source(); test_cases_fields_units(); test_not_measured()
    print("PASS octave contract")
