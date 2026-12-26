#!/usr/bin/env python3
"""Static checks for ros2_control prep (#86/#151/#154). No ROS2/Gazebo needed.

unittest-discoverable: python3 -m unittest discover -s gazebo-dynamic/tests -p 'test_ros2_prep.py'
Also runnable directly: python3 gazebo-dynamic/tests/test_ros2_prep.py
"""
import os, unittest, xml.etree.ElementTree as ET

class TestRos2Prep(unittest.TestCase):
    def test_prep(self):
        root_dir = os.path.join(os.path.dirname(__file__), "..", "ros2")
        urdf = ET.parse(os.path.join(root_dir, "urdf", "delta.urdf.xacro")).getroot()
        src = open(os.path.join(root_dir, "urdf", "delta.urdf.xacro")).read()
        for name in ("motor_0", "motor_1", "motor_2", "suction"):
            assert f'name="{name}"' in src, name
        limits = [j.find("limit") for j in urdf.iter("joint") if j.find("limit") is not None]
        assert limits and all(l.get("effort") == "1.40" for l in limits), limits
        # #151 consistency with SDF motor joints (gen_world.py): limits + tangential axes
        assert all((l.get("lower"), l.get("upper"), l.get("velocity")) == ("-0.35", "1.45", "10.47") for l in limits), limits
        for axis in ("-1 0 0", "0.5 -0.866025 0", "0.5 0.866025 0"):
            assert f'axis="{axis}"' in src, axis
        rc = urdf.find("ros2_control"); assert rc is not None
        cmds = {c.get("name") for c in rc.iter("command_interface")}
        assert {"position", "effort", "enable"} <= cmds, cmds
        yaml = open(os.path.join(root_dir, "config", "controllers.yaml")).read()
        for needle in ("joint_trajectory_controller", "motor_0", "update_rate: 200"):
            assert needle in yaml, needle
        launch = open(os.path.join(root_dir, "launch", "delta_control.launch.py")).read()
        assert "ros2_control_node" in launch and "spawner" in launch
        launch_src = open(os.path.join(root_dir, "launch", "delta_control.launch.py")).read()
        # #154: xacro expanded at launch, robot_description to both nodes
        assert "xacro" in launch_src and "Command" in launch_src
        assert launch_src.count('"robot_description": robot_description') == 2
        assert "open(urdf).read()" not in launch_src

if __name__ == "__main__":
    unittest.main(verbosity=2)
