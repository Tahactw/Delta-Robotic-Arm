"""ros2_control prep (#86): bring-up launch stub.

Starts controller_manager with the prep URDF + controllers.yaml and spawns
the broadcaster/trajectory controllers. Sim/mock only until the hardware
interface lands; no behaviour change to gazebo-dynamic.
"""
import os
from launch import LaunchDescription
from launch_ros.actions import Node
from ament_index_python.packages import get_package_share_directory


def generate_launch_description():
    pkg = get_package_share_directory("delta_ros2_control")
    urdf = os.path.join(pkg, "urdf", "delta.urdf.xacro")
    controllers = os.path.join(pkg, "config", "controllers.yaml")
    return LaunchDescription([
        Node(package="controller_manager", executable="ros2_control_node",
             parameters=[controllers], output="screen"),
        Node(package="robot_state_publisher", executable="robot_state_publisher",
             parameters=[{"robot_description": open(urdf).read()}]),
        Node(package="controller_manager", executable="spawner",
             arguments=["joint_state_broadcaster"]),
        Node(package="controller_manager", executable="spawner",
             arguments=["delta_trajectory_controller"]),
    ])
