"""Exact static contract for gazebo-dynamic/results/pid_pd/torque.svg (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "results" / "pid_pd" / "torque.svg"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 72187
    assert hashlib.sha256(data).hexdigest() == (
        "e3f1b369a358986fa7ce7b5208be95df9bb66301922740353398eef00be40bbf"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == (
        '<svg xmlns="http://www.w3.org/2000/svg" width="720" '
        'height="360" font-family="sans-serif" font-size="12">'
    )
    assert lines[-1] == "</svg>"
    labels = re.findall(r"<text[^>]*>([^<]*)</text>", SRC.read_text(encoding="utf-8"))
    assert labels == ["Torque (analytic)", "tau (N*m)", "t (s)", "PID", "PD"]
