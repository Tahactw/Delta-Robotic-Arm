"""Exact static contract for gazebo-dynamic/results/run_result_seed42.json (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import json
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "results" / "run_result_seed42.json"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 1990
    assert hashlib.sha256(data).hexdigest() == (
        "c18e7f9bab923ef2f2c705f7165c42f099e0e01956b1ab5243768b7ebd987705"
    )


def test_ordered_keys():
    doc = json.loads(SRC.read_text(encoding="utf-8"))
    assert list(doc.keys()) == [
        "counts", "sorted", "cubes", "belt", "seed",
        "sim_time", "events", "final", "verified",
    ]
    assert list(doc["counts"].keys()) == ["red", "green", "blue"]
    assert len(doc["events"]) == 6
    for event in doc["events"]:
        assert list(event.keys()) == ["cube", "color", "detect_x", "y", "vel", "t"]
    assert list(doc["final"].keys()) == [
        "cube_0_red", "cube_1_green", "cube_2_blue",
        "cube_3_red", "cube_4_green", "cube_5_blue",
    ]
    for entry in doc["final"].values():
        assert list(entry.keys()) == ["pos", "in_correct_box"]
