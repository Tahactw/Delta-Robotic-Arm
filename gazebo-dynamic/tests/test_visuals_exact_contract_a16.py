"""Exact static contract for gazebo-dynamic/VISUALS.md (Delta #528).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "VISUALS.md"
HEADINGS = [
    "# Visuals, studio scene, HUD and presentation assets (issue #8)",
    "## What changed (visuals only — dynamics unchanged)",
    "## Honest limits",
    "## Regenerate assets",
    "## Baseline to compare (Dash, issue #3, main @ 9589105)",
]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 3142, len(b)
    assert hashlib.sha256(b).hexdigest() == "c91e800659ec3964c595134fd8f7f557947eceffe46cc217edf0398ef1ca21e8"
    lines = b.decode().splitlines()
    assert lines[0] == HEADINGS[0]
    assert [l for l in lines if l.startswith("#")] == HEADINGS

if __name__ == "__main__":
    test_contract()
    print("PASS visuals exact contract")
