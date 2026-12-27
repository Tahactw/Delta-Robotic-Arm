"""Exact static contract for pid_compare.json (Delta #642).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only, no sim.
"""
import hashlib, json, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "results/pid_compare.json"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 3539, len(b)
    assert hashlib.sha256(b).hexdigest() == "cb77b92e8774144ec4e4b138c3c1641a5baa14fffed9baf7d372885883d308b9"
    o = json.loads(b)
    assert list(o) == ["gains", "bench_step", "ki_sweep_payload", "gazebo"]
    assert list(o["gains"]) == ["kp", "kd", "ki_pid", "ki_pd", "cap_nm"]
    assert list(o["bench_step"]) == ["PD_payload0.0", "PD_payload0.05", "PID_payload0.0", "PID_payload0.05"]
    assert len(o["ki_sweep_payload"]) == 6

if __name__ == "__main__":
    test_contract()
    print("PASS pid_compare json exact contract")
