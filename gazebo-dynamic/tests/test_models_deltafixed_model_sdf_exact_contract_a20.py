"""Exact static contract for models/DeltaFixed/model.sdf (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "models" / "DeltaFixed" / "model.sdf"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 13825
    assert hashlib.sha256(data).hexdigest() == (
        "cd81d0a459411d1bf0f413814bded96258626639bec982e71da06ece4b3d25ea"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 205
    assert lines[0] == '<?xml version="1.0"?>'
    assert [line for line in lines if line.strip()][-1] == "</sdf>"
    assert '<sdf version="1.10">' in lines
    assert '  <model name="DeltaFixed">' in lines
    assert "    <self_collide>false</self_collide>" in lines
    assert re.findall(r'<link name="([^"]+)"', text) == [
        "base_link", "upperarm_1", "forearm_1_1", "forearm_1_2",
        "upperarm_2", "forearm_2_1", "forearm_2_2", "upperarm_3",
        "forearm_3_1", "forearm_3_2", "end_effector",
    ]
    assert re.findall(
        r'<joint name="([^"]+)" type="([^"]+)"', text
    ) == [
        ("base_fixed", "fixed"),
        ("motor_1", "revolute"),
        ("elbow_universal_1_1", "universal"),
        ("effector_universal_1_1", "universal"),
        ("elbow_universal_1_2", "universal"),
        ("effector_universal_1_2", "universal"),
        ("motor_2", "revolute"),
        ("elbow_universal_2_1", "universal"),
        ("effector_universal_2_1", "universal"),
        ("elbow_universal_2_2", "universal"),
        ("effector_universal_2_2", "universal"),
        ("motor_3", "revolute"),
        ("elbow_universal_3_1", "universal"),
        ("effector_universal_3_1", "universal"),
        ("elbow_universal_3_2", "universal"),
        ("effector_universal_3_2", "universal"),
    ]
    assert re.findall(
        r'<plugin filename="([^"]+)" name="([^"]+)"', text
    ) == [
        ("gz-sim-joint-position-controller-system",
         "gz::sim::systems::JointPositionController"),
        ("gz-sim-joint-position-controller-system",
         "gz::sim::systems::JointPositionController"),
        ("gz-sim-joint-position-controller-system",
         "gz::sim::systems::JointPositionController"),
        ("gz-sim-pose-publisher-system",
         "gz::sim::systems::PosePublisher"),
        ("gz-sim-joint-state-publisher-system",
         "gz::sim::systems::JointStatePublisher"),
    ]
    assert re.findall(r"<joint_name>([^<]+)</joint_name>", text) == [
        "motor_1", "motor_2", "motor_3",
        "motor_1", "motor_2", "motor_3",
    ]
