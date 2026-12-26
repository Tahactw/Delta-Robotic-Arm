"""Exact static contract for .gitignore (Delta #512).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / ".gitignore"
LINES = ["__pycache__/", ".venv/", "pickplace/frames/",
         "pickplace/run_summary.json", "pickplace/wobble_log.json",
         ".env", ".env.*", "*.key", "*.pem"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 115, len(b)
    assert hashlib.sha256(b).hexdigest() == "20a360fc6292afec0d829fb4a0afb102e6c49e9733fcd197224af927e93239a9"
    t = b.decode()
    assert t.splitlines() == LINES, t.splitlines()
    assert t.endswith("\n") and not t.endswith("\n\n")
    assert len(t.splitlines()) == 9

if __name__ == "__main__":
    test_contract()
    print("PASS gitignore exact contract")
