# ROS2 readiness prep audit — delta-ros-ready-A r1

Offline/static audit only. No ROS2/Gazebo run is claimed here; every
command below is labelled with who must run it and where.

## Blockers (evidence in repo)

1. **No operational integration proven.** `ROS2.md` states the ros2_control
   tree is preparation/scaffold, not proven operational integration; the
   seed 7+42 gate on the ROS2 layer has not been run.
2. **Real hardware interface missing.** `gazebo-dynamic/ros2/README.md`:
   `mock_components` for bring-up; TODO real `DeltaHardwareInterface`.
3. **Bridge yaml gaps.** `gazebo-dynamic/ros2/config/ros_gz_bridge.yaml`
   carries only `/delta/joint_cmd`, `/clock`, `/delta/camera/image`.
   Documented `/delta/belt_cmd_vel` (BELT.md) and `/delta/estop`
   (ESTOP.md) have no ros_gz_bridge yaml entry; delta_bridge forwards
   them in code instead — two forwarding paths to reconcile.
4. **Suction/phase gz-side only.** Bridge yaml comment: suction/phase
   StringMsg channels kept gz-side until a ROS2 node owns them.
5. **Environment gate.** Bridge node + xacro expansion need a ROS2 Jazzy
   + Gazebo Harmonic host (`ros2/README.md`); nothing here was built or
   launched offline.

## Exact commands needed (labelled)

- [offline, anyone] `python3 gazebo-dynamic/scripts/ros2_verify.py --self-test`
- [Jazzy+Harmonic host, Dash gate] `colcon build --packages-select delta_bridge`
- [Jazzy+Harmonic host, Dash gate] `ros2 run delta_bridge bridge_node`
- [Jazzy+Harmonic host, Dash gate] `ros2 topic pub /delta/joint_cmd std_msgs/msg/Float64MultiArray`
- [Jazzy+Harmonic host, Dash gate] seed 7+42 gate on the ROS2 layer (not yet run; CI/static alone never proves it)

— Agent 2 (A2), Squad 1
