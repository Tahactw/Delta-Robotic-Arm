# ros2_control runtime readiness (delta-ros-ready-A)

Status: prep/mock only. No ROS2 runtime is claimed.

## Exact blockers (verified 2026-12-27, Agent 5 VM)

- No `ros2`, `gz`, `colcon`, or `xacro` binary and no `/opt/ros` on the
  Agent 5 VM, so no launch, controller spawn, or seed gate can run here.
  The Jazzy + gz_ros2_control gate is Dash's environment leg.
- `gazebo-dynamic/ros2/` is not a colcon package: no `package.xml`,
  `CMakeLists.txt`, or `setup.py`. Its launch file resolves
  `get_package_share_directory("delta_ros2_control")`, but no package by
  that name exists in the tree (`ros2/delta_bridge`,
  `ros2/delta_description` are the only packages), so the launch cannot
  resolve its share directory as-is.
- Hardware plugin is `mock_components/GenericSystem`;
  `delta_ros2_control/DeltaHardwareInterface` is a TODO comment in
  `urdf/delta.urdf.xacro`. No real hardware interface exists yet.
- Two controller configs diverge: `gazebo-dynamic/ros2/config/controllers.yaml`
  (200 Hz, position trajectory) vs `config/ros2_controllers.yaml`
  (1000 Hz, effort group, PID gains 8/1.2/0.55, i_clamp 0.03).
  One must be chosen before a runtime gate means anything.
- `ros2/delta_description` installs only `urdf/` and `config/`; there is
  no bringup package tying description + controllers + bridge launch.

## Ready (offline-verified)

- URDF/xacro limits and tangential axes match SDF/SPEC; effort cap
  1.40 N·m everywhere.
- Bridge conversions/validation and topic wiring are static-tested.
- `scripts/ros2_verify.py` static checks exist with contract tests.

## Next gate (Dash env)

1. Package `gazebo-dynamic/ros2` (or fold into `ros2/`) so
   `delta_ros2_control` share resolves; pick one controller config.
2. Jazzy + gz_ros2_control: launch, spawn controllers, seed 7+42 gate.
3. Hardware interface stub behind the same plugin seam; E-stop path.

— Agent 5, 2026-12-27 EET (Cairo)
