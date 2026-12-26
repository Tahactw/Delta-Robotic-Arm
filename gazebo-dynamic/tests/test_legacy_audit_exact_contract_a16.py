"""Exact static contract for pickplace/LEGACY_AUDIT.md (Delta #575).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/LEGACY_AUDIT.md"
HEADINGS = [
    "# Legacy quarantine audit: `pickplace/` vs `gazebo-dynamic/` (issue #171)",
    "## Canonical vs legacy",
    "## Classification by file group",
    "## Quarantine rules (proposed, for Dash/Remy to ratify)",
    "## What must stay (summary)",
]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 4655, len(b)
    assert hashlib.sha256(b).hexdigest() == "e9d80c16976b836196246669838fdab9fbae0b477062e480913e96e14a2f906f"
    lines = b.decode().splitlines()
    assert lines[0] == HEADINGS[0]
    assert [l for l in lines if l.startswith("#")] == HEADINGS

if __name__ == "__main__":
    test_contract()
    print("PASS legacy audit exact contract")
