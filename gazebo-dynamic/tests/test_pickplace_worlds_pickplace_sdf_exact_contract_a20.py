"""Exact static contract for pickplace/worlds/pickplace.sdf (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "pickplace" / "worlds" / "pickplace.sdf"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 54198
    assert hashlib.sha256(data).hexdigest() == (
        "1b39e9e60d1462d2bb0603e6f7ddc66538ee564332493faba9d38ec5cde5a535"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 442
    assert lines[0] == '<?xml version="1.0"?>'
    assert lines[-1] == "</world></sdf>"
    assert lines[1] == '<sdf version="1.10">'
    assert lines[2] == '<world name="pickplace">'
    assert lines[3] == '  <physics name="default" type="bullet">'
    assert re.findall(r'<plugin filename="([^"]+)"\s+name="([^"]+)"', text) == [
        ("libPickPlace.so", "PickPlace"),
        ("gz-sim-physics-system", "gz::sim::systems::Physics"),
        ("gz-sim-user-commands-system", "gz::sim::systems::UserCommands"),
        ("gz-sim-scene-broadcaster-system",
         "gz::sim::systems::SceneBroadcaster"),
        ("gz-sim-sensors-system", "gz::sim::systems::Sensors"),
        ("gz-sim-apply-link-wrench-system",
         "gz::sim::systems::ApplyLinkWrench"),
        ("gz-sim-apply-joint-force-system",
         "gz::sim::systems::ApplyJointForce"),
        ("gz-sim-track-controller-system",
         "gz::sim::systems::TrackController"),
    ]
    assert "  <scene>" in text
    assert re.findall(r'<light name="([^"]+)"', text) == ["sun", "fill"]
    models = re.findall(r'<model name="([^"]+)"', text)
    assert len(models) == 85
    assert models[:3] == ["floor", "table", "belt"]
    assert models[-2:] == ["main_camera", "vision_camera"]
    counts = {
        tag: len(re.findall(rf"<{tag}[\s>]", text))
        for tag in (
            "link", "joint", "include", "visual", "collision", "sensor",
        )
    }
    assert counts == {
        "link": 86, "joint": 0, "include": 0,
        "visual": 121, "collision": 26, "sensor": 2,
    }
    assert re.findall(r'<sensor name="([^"]+)"', text) == [
        "main_cam", "vision_cam",
    ]
