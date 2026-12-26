"""ros2_control prep (#86/#154): bring-up launch stub.

Expands delta.urdf.xacro with xacro at launch time and passes the
resulting robot_description to BOTH ros2_control_node and
robot_state_publisher (raw xacro is not a valid robot_description).
Sim/mock only until the hardware interface lands.
"""
import os
from launch import LaunchDescription
from launch.substitutions import Command, FindExecutable
from launch_ros.actions import Node
from launch_ros.parameter_descriptions import ParameterValue
from ament_index_python.packages import get_package_share_directory


def generate_launch_description():
    pkg = get_package_share_directory("delta_ros2_control")
    urdf = os.path.join(pkg, "urdf", "delta.urdf.xacro")
    controllers = os.path.join(pkg, "config", "controllers.yaml")
    robot_description = ParameterValue(
        Command([FindExecutable(name="xacro"), " ", urdf]), value_type=str)
    return LaunchDescription([
        Node(package="controller_manager", executable="ros2_control_node",
             parameters=[{"robot_description": robot_description}, controllers],
             output="screen"),
        Node(package="robot_state_publisher", executable="robot_state_publisher",
             parameters=[{"robot_description": robot_description}]),
        Node(package="controller_manager", executable="spawner",
             arguments=["joint_state_broadcaster"]),
        Node(package="controller_manager", executable="spawner",
             arguments=["delta_trajectory_controller"]),
    ])
