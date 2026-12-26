"""Exact static contract for ros2/README.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only; never runs ROS2/Gazebo/run.sh.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "ros2" / "README.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 2790
    assert hashlib.sha256(data).hexdigest() == (
        "37563e9af0a9704209a8aa918be21a880da4432de7ea0d5422948a206651f63b"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# ROS2 bridge / URDF stage (issue #85)"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## Pieces",
        "## Run (ROS2 Jazzy + Gazebo Harmonic host)",
        "## Verification / limits",
    ]
