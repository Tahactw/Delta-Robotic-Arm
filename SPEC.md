# SPEC.md — Delta Robot shared specification

Every agent reads this file before starting work in this repository. If code and this file disagree, stop and report the conflict to Remy; do not silently change a contract.

## Architecture
- `gazebo-dynamic/` is the dynamic Gazebo simulation: Python control/vision/kinematics, C++ `DeltaControl` plugin, SDF world, tests and run scripts.
- `pickplace/` is the earlier pick-and-place simulation and vision test surface.
- `models/`, `worlds/`, `cad/` and `scripts/` hold shared geometry/model generation assets.
- The controller is torque-limited PD today; PID work must be compared against that baseline on the same scenario before replacing it.
- ROS 2 is a migration target, not yet a complete package in this repo. Bridge existing topics first, then URDF/xacro and `ros2_control`; do not claim sim-to-real until the same controllers/settings run through the hardware interface.

## API / interface contracts
- `/delta/joint_cmd`: three joint commands (`Vector3d`) from Python control to the plugin.
- `/delta/suction`: suction on/off command; `/delta/phase`: current task phase.
- Belt command: `track_cmd_vel`; cameras: `/main_cam`, `/vision_cam`, `/closeup_cam`.
- Output-shaft torque cap: **1.40 N·m**. Geometry: Rb 74.65 mm, Rp 34.7 mm, L1 129.9 mm, L2 315.7 mm.
- Forearm and upper arm are aluminium. Product name in deliverables: **Delta Robot**, never Delta X.
- Simulation claims must state seed/scenario and limits. Seed 7 and seed 42 sorting gates are 6/6 unless a task explicitly defines a stronger gate.
- Suction and forearm-spin behaviour must be measured before/after; a merged audit is not a physical fix.

## Ownership to reduce conflicts
- **Dash / Team A:** control, kinematics, PID, plugin, ROS 2 bridge/URDF/`ros2_control` implementation (`gazebo-dynamic/scripts/control.py`, `kinematics.py`, `gazebo-dynamic/plugin/`, ROS 2 files).
- **Barry / Team B:** vision, suction, forearm/world/assets, hardware-interface preparation, documentation and independent verification (`vision.py`, suction/forearm audits, `worlds/`, `models/`, docs).
- Shared files (`SPEC.md`, CI, `main.py`, scenario/config, tests covering both sides) need the other leader's review before merge.
- Leaders distribute, follow up, review and merge. Leaders do not solve workers' issues themselves except integration. Nobody merges their own work.

## Merge gate
CI is the primary technical judge: `lint`, `test`, `build`, then `gate` must all be green. The leader reviews logic and code quality; GitHub branch protection must block merge while `gate` is not green.
