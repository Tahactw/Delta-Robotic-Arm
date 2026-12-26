"""Static contract for gazebo-dynamic/ros2/README.md legacy prep (#414).

Text assertions only. No ROS2/Gazebo execution, no simulation.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic/ros2/README.md"


def _t():
    return DOC.read_text(encoding="utf-8")


def test_prep_only_bound():
    t = _t()
    assert "Prep stage only — no dynamics/behaviour change, no hardware yet." in t
    assert "description + config only, validated offline" in t
    assert "no ROS2 runtime is" in t and "Jazzy environment runs it" in t
    assert "ROS2 runtime is claimed" not in t.replace("no ROS2 runtime is\nclaimed", "")


def test_first_prep_stage():
    t = _t()
    for s in ["3 motor joints", "effort cap 1.40 N·m",
              "plugin/DeltaControl.cc", "suction gpio", "mock_components",
              "TODO: real `DeltaHardwareInterface`",
              "joint_state_broadcaster", "joint_trajectory_controller",
              "position command, 200 Hz manager", "spawner stub (sim/mock)"]:
        assert s in t, s


def test_dash_stage0():
    t = _t()
    for s in ["gen_urdf.py", "Rb/Rp/L1/L2/ZB", "effort 1.40 / velocity 10.47",
              "damping 0.02 / friction 0.011",
              "parallelogram", "fixed-joint", "loop-closure authority",
              "<ros2_control>", "motor0..2",
              "gz_ros2_control/GazeboSimSystem"]:
        assert s in t, s


def test_controllers_bridge():
    t = _t()
    for s in ["controller_manager @1000 Hz", "JointStateBroadcaster",
              "JointGroupEffortController", "kp 8, kd 0.55, ki 1.2, i_clamp 0.03",
              "PD = i 0", "/delta/joint_cmd", "/clock",
              "stay gz-side until a ROS2 node owns pick logic"]:
        assert s in t, s


def test_next_stages_future():
    t = _t()
    assert "Next stages (need ROS2 Jazzy + gz_ros2_control installed):" in t
    assert "seed 7+42 gate" in t
    assert "E-stop" in t


def test_no_upgraded_wording():
    t = _t().lower()
    for phrase in ["hardware present", "canonical", "next stages done",
                   "runtime present", "hardware interface present",
                   "already done", "now canonical"]:
        assert phrase not in t, phrase
