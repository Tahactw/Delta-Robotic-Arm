# ROS2 URDF/xacro audit — Agent 16 (local draft)

Date: 2026-12-27 EET (Cairo). Static audit only: no Gazebo, Octave, ROS2,
xacro expansion, or simulation run (sim HOLD). Nanolize blocked/not used.
Intended path when an Issue exists: `ros2/docs/audit-urdf-xacro-a16.md`.
No GitHub writes were made for this draft (secondary rate limit).

## Scope read
`SPEC.md`, `ros2/delta_description/urdf/delta.urdf.xacro`,
`ros2/delta_description/config/controllers.yaml`, `ros2/README.md`,
`ros2/check_constants.py`, `ros2/delta_bridge/` node + conversions,
both `package.xml` files, `CMakeLists.txt`, `setup.py`, repo tree.

## Matches SPEC
- Geometry Rb 74.65 mm, Rp 34.7 mm, L1 129.9 mm, L2 315.7 mm and
  effort/torque cap 1.40 N·m match SPEC exactly.
- `/delta/joint_cmd`, `/delta/suction`, `/delta/phase` names match SPEC;
  belt topic is bridged as `/model/conveyor/link/belt/track_cmd_vel`.
- Honest scope is stated in-file: URDF tree, no Delta loop closure,
  rods/closure stay in SDF+plugin, platform TF-fixed at nominal pose.
  No sim-to-real claim is made, consistent with SPEC.
- Product name is Delta Robot; no Delta X.

## Findings (report, do not silently fix — Dash/Team A owns ROS2)
1. **Joint limits are placeholders that cut reachable workspace.**
   URDF/bridge q in [-0.9, 1.9] rad; in-file provenance says finer
   ik() sweeps reach qmax ~1.98, so 1.9 is not a margin, and SDF motor
   limits are narrower (-0.35..1.45). Bridge therefore accepts
   commands the SDF joint cannot reach and rejects some reachable q.
   Needs leader decision + mechanical hard-stop source.
2. **Velocity limit 8.0 rad/s is not in SPEC** and is labelled a
   placeholder mirroring the actuator model, not a hardware limit.
   Same provenance class as finding 1; keep labelled, do not promote.
3. **L2/forearm rods are absent as links.** L2 is a property only;
   no forearm/rod links, ball joints, or loop closure (by design,
   stated). Platform and suction cup are fixed joints at nominal
   pose, so TF/visualisation will not show real platform motion.
   Any consumer must not treat this URDF as the dynamic model.
4. **Position-only ros2_control vs torque-limited PD/PID in SPEC.**
   Command interface is position only, no effort interface, although
   effort limit 1.40 is declared. controllers.yaml uses
   JointTrajectoryController at 100 Hz; SPEC/plugin path is torque
   PD/PID with /delta/joint_cmd semantics. Equivalence of settings
   for sim-to-real is therefore not established by this stage.
5. **Inertias/masses partly unsourced in-file.** Upperarm 0.112 kg
   cites gen_world/plugin; base 0.5 kg, platform 0.055 kg, cup
   0.01 kg and all inertia tensors have no source comment. Aluminium
   material (SPEC) is not represented. Do not use for dynamics.
6. **No launch files.** Tree has no launch/ in either package, so
   robot_state_publisher, controller_manager spawning, and xacro
   argument wiring (sim/hardware_plugin) have no runnable entry
   point in repo; README run steps build only delta_bridge and
   expand xacro manually. delta_description is not in the README
   colcon command.
7. **README drift.** README says belt command and joint feedback
   are not bridged, but bridge_node.py bridges belt_cmd_vel and
   estop (#146/#153). Joint feedback/state publishing from gz to
   ROS2 is still absent (no joint_states source in bridge).
8. **check_constants.py checks only the first URDF limit effort**
   (`limits[0]`); motor1/motor2 effort drift would pass. It also
   does not check q/velocity limits, ZB, phis, or controllers rate.
9. **Defaults:** `sim:=true` default and mock hardware plugin
   default are safe for a stage, but a real-hardware launch must
   explicitly pass sim:=false + hardware_plugin; nothing guards
   against silently running mock components.
10. **Collision geometry incomplete:** upperarms have collision
    cylinders; base, platform, suction cup have visual only.
    Fine for visualisation, not for collision checking.

## Recommendation
Keep as kinematic/visual + interface stage exactly as labelled.
Before any sim-to-real or dynamics claim: leader decision on q and
velocity limits with mechanical source, effort interface or explicit
position-control equivalence evidence, launch wiring, joint-state
feedback, and seed7/42 gate on a Jazzy/Harmonic host by Dash/Team A.
Report conflicts to Remy via Barry per SPEC; A16 changes no ROS2 files.

— Agent 16, 2026-12-27 EET (Cairo)

## Legacy gazebo-dynamic/ros2 comparison (#1608)
| Item | ros2/delta_description | gazebo-dynamic/ros2 legacy | SPEC |
|---|---|---|---|
| Rb/Rp/L1/L2 | 0.07465/0.0347/0.1299/0.3157 MATCH | gen_urdf imports kinematics constants; URDF origins Rb, lengths L1/L2 MATCH | 74.65/34.7/129.9/315.7 mm |
| ZB | 0.62 | 0.62 MATCH | not in SPEC |
| Joints | motor0-2 | xacro motor_0-2 (name mismatch), URDF motor0-2 | — |
| q limits | -0.9..1.9 placeholder | -0.35..1.45 SDF-aligned | not in SPEC |
| Effort | 1.40 MATCH | 1.40 MATCH | 1.40 N·m |
| Velocity | 8.0 placeholder | 10.47 SDF placeholder | not in SPEC |
| Command iface | position only | xacro position+effort ±1.40; URDF effort only | torque-limited PD/PID |
| Hardware plugin | sim arg gz/mock swap | xacro mock only; URDF gz only, no swap arg | migration target |
| Platform/rods | platform fixed, no rods | platform fixed, rods fixed visual | loop closure in plugin |
| Robot name | delta | delta / delta_robot | Delta Robot product |
Verified: static text values above. Unverified: xacro expansion,
check_urdf, colcon, launch, any ROS2/Gazebo run (sim HOLD).
