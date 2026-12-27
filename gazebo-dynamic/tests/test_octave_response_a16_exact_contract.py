"""Exact static contract for octave-pid-b/octave_response_A16.m (Delta #609).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only, no Octave.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "octave-pid-b/octave_response_A16.m"
LINES = [
    "% octave_response_A16.m -- GNU Octave reproducibility (Delta Issue #186)",
    "cases = {'PD_payload0.0','PD_payload0.05','PID_payload0.0','PID_payload0.05'};",
    "fields = {'overshoot_pct','settling_s','ss_error_mrad','rms_error_mrad','peak_torque_nm','rms_torque_nm','saturation_pct'};",
    "units  = {'%','s','mrad','mrad','N*m','N*m','%'};",
]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 2041, len(b)
    assert hashlib.sha256(b).hexdigest() == "f09c88c6a5d3b7f30f5b875a43e005728bf0b463e7d81b629f8d6b6c67d1cbfe"
    lines = b.decode().splitlines()
    assert lines[0] == LINES[0]
    pos = [lines.index(l) for l in LINES]
    assert pos == sorted(pos), pos

if __name__ == "__main__":
    test_contract()
    print("PASS octave response exact contract")
