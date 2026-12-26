"""Exact static contract for gazebo-dynamic/ESTOP.md (Delta #538).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "ESTOP.md"
KEYS = ["Topic: `/delta/estop`", "- Engage:", "- Reset:", "- Bridge:",
        "- Verify:", "- Physics evidence"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 674, len(b)
    assert hashlib.sha256(b).hexdigest() == "171b91db945434b3128621991e22528f15c94078193584e899f0f533a8b1244e"
    lines = b.decode().splitlines()
    assert lines[0] == "# E-stop runbook (#153)"
    pos = [next(i for i, l in enumerate(lines) if l.startswith(k)) for k in KEYS]
    assert pos == sorted(pos), pos

if __name__ == "__main__":
    test_contract()
    print("PASS estop exact contract")
