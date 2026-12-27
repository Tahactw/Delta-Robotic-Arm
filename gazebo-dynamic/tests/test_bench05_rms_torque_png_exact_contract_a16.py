"""Exact static contract for bench_05_rms_torque_nm.png (Delta #626).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, no Octave/Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "octave-pid-b/graphs-A17/bench_05_rms_torque_nm.png"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 14979, len(b)
    assert hashlib.sha256(b).hexdigest() == "9fc5984db0bc87b908d06d5a9ef8f4c6d2be0329755c0e9d5c7810beecbc202c"
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    assert struct.unpack(">IIBB", b[16:26]) == (418, 314, 8, 2)

if __name__ == "__main__":
    test_contract()
    print("PASS bench05 png exact contract")
