"""Exact static contract for octave-pid-b/05-verification-A20.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only; never runs Octave/Gazebo/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "octave-pid-b" / "05-verification-A20.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 7860
    assert hashlib.sha256(data).hexdigest() == (
        "e18b890d210bf2d49a538176f3c898980e501c28426585e78a25ed2a66c695c6"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# octave-pid-B — A20 independent verification (Issue #189)"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## Verdict per piece",
        "## A16 script checks (independent)",
        "## Blockers to close this verification fully",
        "## Update 2026-12-26 18:19 Africa/Cairo",
        "## Update 2026-12-26 18:39 Africa/Cairo — Octave run done",
        "## Correction 2026-12-26 18:39 Africa/Cairo",
        "## Final update 2026-12-26 18:39 Africa/Cairo (deadline order)",
        "## Evidence update 2026-12-26 18:40 Africa/Cairo",
        "## Final verdicts 2026-12-26 19:19 Africa/Cairo",
    ]
