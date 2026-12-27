"""Exact static contract for octave-pid-b/01-data-inventory-A15.md (Delta #594).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only, no Octave.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "octave-pid-b/01-data-inventory-A15.md"
HEADINGS = [
    "# Octave PID-B — project-data inventory and source trace (Agent 15)",
    "## Source table (all paths verified present on current main)",
    "## Measured vs not-measured",
    "## Guidance for A16/A17/A19",
]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 3989, len(b)
    assert hashlib.sha256(b).hexdigest() == "14c6d87dad800da06af8d034cd0aa99e6e366dc4d7de06f971099b8abfb0c2d5"
    lines = b.decode().splitlines()
    assert lines[0] == HEADINGS[0]
    assert [l for l in lines if l.startswith("#")] == HEADINGS

if __name__ == "__main__":
    test_contract()
    print("PASS octave inventory exact contract")
