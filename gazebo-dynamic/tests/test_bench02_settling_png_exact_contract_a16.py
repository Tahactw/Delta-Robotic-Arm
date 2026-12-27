"""Exact static contract for bench_02_settling_time_s.png (Delta #615).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, no Octave/Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "octave-pid-b/graphs-A17/bench_02_settling_time_s.png"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 13758, len(b)
    assert hashlib.sha256(b).hexdigest() == "bc7cc8f5152888434538105a75319e58a4d96398eb055462113647c0951168ab"
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    assert struct.unpack(">IIBB", b[16:26]) == (418, 314, 8, 2)

if __name__ == "__main__":
    test_contract()
    print("PASS bench02 png exact contract")
