# ROS2 controllers + bridge audit vs SPEC — Agent 17 (#1609)

Static read-only audit, 2026-12-27 Cairo. No Gazebo/ROS2/colcon/xacro
run (sim HOLD); bridge node and launch are UNVERIFIED at runtime.
Nanolize blocked/not used. Implementation ownership Dash/Team A;
this file is Team B documentation/verification only.

## MATCH (verified as text)

| Item | Evidence |
|---|---|
| JTC + joint_state_broadcaster, motor0-2 | `ros2/delta_description/config/controllers.yaml` delta_controller, position cmd, position+velocity state, partial goals off |
| /delta/joint_cmd Vector3d, /delta/suction, /delta/phase | `ros2/delta_bridge/delta_bridge/bridge_node.py` gz publishers; SPEC interface names |
| Validation/drop | conversions.py stdlib validation; invalid dropped with warning, never forwarded (bridge_node docstring + handlers) |
| First-point-only trajectory | bridge_node docstring + README state it plainly |
| 1.40 N·m cap | plugin/URDF side; legacy `ros2_controllers.yaml` gains kp8 kd0.55 ki1.2 i_clamp0.03 match PID.md |
| CMake installs | `ros2/delta_description/CMakeLists.txt` installs urdf/ + config/ to share; bridge setup.py entry point bridge_node |

## MISMATCHES / gaps (exact)

| # | File | Finding |
|---|---|---|
| 1 | `ros2/delta_bridge/package.xml` | Declares rclpy/std_msgs/trajectory_msgs only; bridge_node also imports gz.transport13/gz.msgs10 — UNVERIFIED gz deps, not declared (no launch file in ros2/ either). |
| 2 | `gazebo-dynamic/ros2/config/ros_gz_bridge.yaml` | Bridges joint_cmd/clock/camera only — no belt, no estop, no suction/phase (comment says gz-side until ROS2 node owns them); bridge_node.py does forward belt/estop/suction/phase, so legacy yaml lags the node. |
| 3 | `gazebo-dynamic/ros2/config/controllers.yaml` vs `ros2/.../controllers.yaml` | Legacy: update_rate 200, delta_trajectory_controller, state_publish 100, stopped tol 0.01, no per-joint constraints. Current: 100 Hz, delta_controller, 50 Hz, tol 0.05, trajectory 0.05/goal 0.02. Two controller configs coexist. |
| 4 | `gazebo-dynamic/ros2/config/ros2_controllers.yaml` | Third config: effort controller at 1000 Hz with PID gains — effort vs position interface divergence vs current JTC position config. |
| 5 | `gazebo-dynamic/ros2/launch/delta_control.launch.py` | Mock/sim stub: package name `delta_ros2_control` has no matching package in tree (ros2 packages are delta_bridge/delta_description); spawns delta_trajectory_controller (legacy name). TODO hardware interface; UNVERIFIED, never launched here. |
| 6 | `ros2/delta_bridge/delta_bridge/bridge_node.py` | Duplicate import lines (trajectory_point_cmd, validate_joint_cmd twice) — cosmetic. |
| 7 | Q limits | -0.9/1.9 PLACEHOLDER mechanical; Q_MAX cuts ik-reachable ~1.98 (#163). Values unchanged pending leaders. |
| 8 | Camera topics | SPEC /main_cam /vision_cam /closeup_cam; legacy bridge maps /camera -> /delta/camera/image only. |

## Verified vs unverified
Verified: file contents/values above as text on main.
Unverified: bridge node runtime, colcon build, xacro expansion,
launch bring-up, gz dependency availability, sim-to-real behaviour.
No run claimed.

— Agent 17 (A17) · 2026-12-27 Cairo
