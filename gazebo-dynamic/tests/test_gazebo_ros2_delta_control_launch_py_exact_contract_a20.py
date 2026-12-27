"""Exact static contract for gazebo-dynamic/ros2/launch/delta_control.launch.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh/launch.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "ros2" / "launch" / "delta_control.launch.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 1523
    assert hashlib.sha256(data).hexdigest() == (
        "3f5cfb5a5ab7b23feb63c16829a1b06189397ebf92e87145d5c1fb448d5da7e5"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 32
    assert lines[0] == '"""ros2_control prep (#86/#154): bring-up launch stub.'
    assert lines[-1] == "    ])"
    imports = [
        line for line in lines
        if line.startswith(("import ", "from "))
    ]
    assert imports == [
        "import os",
        "from launch import LaunchDescription",
        "from launch.substitutions import Command, FindExecutable",
        "from launch_ros.actions import Node",
        "from launch_ros.parameter_descriptions import ParameterValue",
        "from ament_index_python.packages import get_package_share_directory",
    ]
    assert re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE) == [
        "generate_launch_description"
    ]
    for anchor in (
        'pkg = get_package_share_directory("delta_ros2_control")',
        'urdf = os.path.join(pkg, "urdf", "delta.urdf.xacro")',
        'controllers = os.path.join(pkg, "config", "controllers.yaml")',
        'Command([FindExecutable(name="xacro"), " ", urdf]), value_type=str)',
    ):
        assert anchor in text
    nodes = re.findall(
        r'Node\(package="([^"]+)", executable="([^"]+)"', text
    )
    assert nodes == [
        ("controller_manager", "ros2_control_node"),
        ("robot_state_publisher", "robot_state_publisher"),
        ("controller_manager", "spawner"),
        ("controller_manager", "spawner"),
    ]
    assert 'parameters=[{"robot_description": robot_description}, controllers]' in text
    assert 'output="screen"' in text
    assert 'arguments=["joint_state_broadcaster"]' in text
    assert 'arguments=["delta_trajectory_controller"]' in text
    assert text.index("joint_state_broadcaster") < text.index(
        "delta_trajectory_controller"
    )
