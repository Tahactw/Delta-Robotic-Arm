"""Launch the Delta ROS2->Gazebo bridge node (Jazzy + Harmonic).

Usage: ros2 launch delta_bridge bridge.launch.py
Requires the Harmonic gz.transport13/gz.msgs10 Python bindings on
the host; bridge_node imports them deferred and fails clearly if
the stack is absent.
"""
from launch import LaunchDescription
from launch_ros.actions import Node


def generate_launch_description():
    return LaunchDescription([
        Node(
            package="delta_bridge",
            executable="bridge_node",
            name="delta_bridge",
            output="screen",
        ),
    ])
