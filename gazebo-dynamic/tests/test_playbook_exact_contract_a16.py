"""Exact static contract for PLAYBOOK.md (Delta #518).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "PLAYBOOK.md"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 1022, len(b)
    assert hashlib.sha256(b).hexdigest() == "42eaa659531db4149320b64148ecda2fc305e1fed51d4c8ebe651898cd406d87"
    lines = b.decode().splitlines()
    assert lines[0] == "# PLAYBOOK.md"
    assert lines[2].startswith("One-line rules from repeated review rejections.")
    rules = [l for l in lines if l.startswith("- ")]
    assert len(rules) == 9, len(rules)
    assert rules[0].startswith("- Measure before/after")
    assert rules[-1].startswith("- Lease heartbeat")

if __name__ == "__main__":
    test_contract()
    print("PASS playbook exact contract")
