"""Exact static contract for gazebo-dynamic/FOREARM_SPIN_AUDIT.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "FOREARM_SPIN_AUDIT.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 8385
    assert hashlib.sha256(data).hexdigest() == (
        "37158b44dfba23a57c3e6264dd887eb933af07c43f4b9f0ed69cdfe6367b209c"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# Forearm axial-rotation audit (Issue #71)"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## Diagnosis",
        "## Fidelity gaps found (pre-fix; all three addressed in #88, physical measurement in gate section below)",
        "## Seed evidence (pre-fix baseline; audit PR changed no model)",
        "## Fix scope as documented pre-fix (implemented in #88)",
        "## Verification of this PR",
        "## Fix applied (#82, Agent 1)",
        "## Retune + gate evidence (#118/#125, Dash, 2026-12-26)",
    ]
