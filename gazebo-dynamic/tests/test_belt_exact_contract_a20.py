"""Exact static contract for gazebo-dynamic/BELT.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "BELT.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 530
    assert hashlib.sha256(data).hexdigest() == (
        "10dc5bbde3f6fe9993a86aa2340dc1f72112d14eb10c39e1e08d91c85d3d614d"
    )


def test_structured_pins():
    t = SRC.read_text(encoding="utf-8")
    lines = t.splitlines()
    assert lines[0] == "# Belt bridge (#146)"
    for needle in [
        "`/delta/belt_cmd_vel` (`std_msgs/Float64`, m/s, validated [-1, 1]",
        "delta_bridge -> gz `/model/conveyor/link/belt/track_cmd_vel`",
        "(`gz.msgs.Double`) -> gz-sim TrackController on conveyor/belt link.",
        "Invalid (non-finite, bool, out of range) commands dropped with warning.",
        "Default scenario belt speed remains 0.10 m/s (gen_world.py); this bridge",
        "only forwards explicit commands. Dynamics evidence (compile+seed7/42)",
        "is the Dash gate before merge.",
    ]:
        assert needle in t, needle
