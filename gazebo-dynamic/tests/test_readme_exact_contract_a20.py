"""Exact static contract for README.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "README.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 5150
    assert hashlib.sha256(data).hexdigest() == (
        "bf1dc7183424cbbaf3fa31496f955e35d35e0de1f9e0d18df1c4d8c9c32715b0"
    )


def test_structured_pins():
    t = SRC.read_text(encoding="utf-8")
    lines = t.splitlines()
    assert lines[0] == "# Delta Robotic Arm — Gazebo simulation"
    assert "> **Canonical simulation: [`gazebo-dynamic/`](gazebo-dynamic/)**" in t
    assert "`gazebo-dynamic/run.sh`" in t
    assert "`gazebo-dynamic/plugin/build.sh`" in t
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## Ground truth: the STEP assembly",
        "## Model",
        "## Run",
        "## Pick-and-place sorting simulation",
    ]
