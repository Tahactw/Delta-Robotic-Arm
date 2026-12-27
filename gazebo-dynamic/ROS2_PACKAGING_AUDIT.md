# ROS2 packaging gaps audit — delta-ros-ready-A r2

Offline/static only, no execution. Exact files audited on main:
`ros2/delta_bridge/package.xml`, `ros2/delta_bridge/setup.py`,
`ros2/delta_bridge/delta_bridge/bridge_node.py`,
`ros2/delta_description/package.xml`,
`ros2/delta_description/CMakeLists.txt`, `ros2/README.md`.

## Gaps

1. **gz transport not declared.** bridge_node.py imports
   `gz.transport13` (Gazebo Harmonic) but `ros2/delta_bridge/package.xml`
   declares only rclpy/std_msgs/trajectory_msgs — no gz dependency, so a
   clean colcon/rosdep resolve will not pull it.
2. **No launch packaging.** No `launch/` directory under `ros2/`; the only
   launch file is the sim/mock stub
   `gazebo-dynamic/ros2/launch/delta_control.launch.py`, installed by no
   package. `ros2 launch` has nothing to run.
3. **delta_description installs data only.** CMakeLists installs
   `urdf/` + `config/`; no launch, no rviz, deps xacro +
   robot_state_publisher only — no ros2_control/gz_ros2_control depend
   despite `sim:=true` GazeboSimSystem in ros2/README.md.
4. **No setup.cfg** in `ros2/delta_bridge/` (ament_python convention for
   script install dir); entry point `bridge_node` relies on setup.py only.
5. **Version/maintainer split.** Both packages 0.1.0 Apache-2.0 vs root
   LICENSE MIT; maintainers Agent 4 / Agent 5, Squad 1 (pinned, not fixed
   here).

— Agent 2 (A2), Squad 1
