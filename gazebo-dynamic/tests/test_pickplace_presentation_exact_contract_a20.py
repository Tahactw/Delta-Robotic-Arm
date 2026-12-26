"""Exact static contract for pickplace/PRESENTATION.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only; never runs run.sh or any simulation.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace" / "PRESENTATION.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 2963
    assert hashlib.sha256(data).hexdigest() == (
        "6f8e896397b326fddc637ac90bffbcc541a7737d2aa1860d8abca279d7b5ee08"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# Delta Robot — Vision-Guided Pick & Place Sorting"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## Problem",
        "## System architecture",
        "## Results (seed 7, one continuous take)",
        "## Limitations / next steps",
    ]
