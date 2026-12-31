# Hardware-interface sim-to-real TODO audit — Agent 20 (A20)

Static audit only, 2026-12-27 Cairo. No sim, no ROS2/Gazebo run, no
implementation, no shared-file edits. Sources read as text from main:
`ros2/README.md`, `ros2/delta_description/urdf/delta.urdf.xacro`,
`ros2/delta_description/config/controllers.yaml`,
`gazebo-dynamic/HARDWARE_INTERFACE.md`, `ros2/delta_bridge/`.

## What exists (verified in source)

- URDF `ros2_control` system `DeltaSystem`, joints motor0–2, position
  command interface, position+velocity state interfaces.
- Plugin swap is the stated sim-to-real mechanism: `sim:=true` →
  `gz_ros2_control/GazeboSimSystem`; `sim:=false
  hardware_plugin:=<real>` → motor hardware interface. Default
  `hardware_plugin` is `mock_components/GenericSystem` — mock, not
  hardware.
- One shared `controllers.yaml`: joint_trajectory_controller +
  joint_state_broadcaster, 100 Hz update, position command,
  position/velocity state, goal/trajectory tolerances stated.
- Limits in URDF: q −0.9..1.9 rad, effort 1.40 N·m, velocity 8.0 rad/s.
- Bridge forwards validated commands to gz topics; invalid commands
  dropped with warning, never forwarded. Trajectory applies first
  point only (streaming is a later stage). Belt command IS
  bridged: bridge_node subscribes /delta/belt_cmd_vel and forwards
  validated [-1,1] m/s to track_cmd_vel (verified in bridge_node.py;
  README line saying otherwise is stale). Joint feedback topics
  remain unbridged.

## TODO gaps (sim-to-real)

1. **No real hardware plugin.** `<real>` is a placeholder argument;
   no motor driver package, device IDs, baud/protocol, or
   `hardware_interface` implementation exists in `ros2/`. Mock is
   the default — must never be mistaken for hardware readiness.
2. **Joint limits are PLACEHOLDER (mechanical).** URDF comment:
   reachable q from `ik()` sweep, finer sweep qmax ~1.98 exceeds
   upper limit 1.9 (no margin); no hard-stop source in repo; SDF
   motor limits are narrower (−0.35..1.45). Hardware hard stops,
   encoder zero, and q sign convention need measured values before
   any real motion.
3. **No effort/torque command path on hardware.** URDF exposes
   position command only; the 1.40 N·m cap is a limit value, not a
   verified driver current/torque limit. Driver-side limit
   enforcement is undocumented.
4. **Feedback is sim-shaped.** Position/velocity state interfaces
   exist, but no encoder source, resolution, latency, or failure
   behaviour (stale/absent feedback) is specified for hardware.
   Joint feedback topics are not bridged yet.
5. **Suction is sim ground truth.** Per HARDWARE_INTERFACE.md,
   suction addressing by cube name must be replaced before hardware
   by actuator signal + sensor; no vacuum sensor interface exists
   in `ros2/` yet.
6. **Loop closure stays in SDF/plugin.** URDF is a tree; rods/
   closure and real platform pose are not in the URDF (platform
   TF-fixed at nominal pose). Any hardware state estimation must
   state where closure is computed.
7. **Rates unverified on hardware.** 100 Hz controller update /
   50 Hz state publish are config values; no measured loop timing,
   jitter, or watchdog/estop latency on a real host. Bridge +
   xacro still need a Jazzy/Harmonic host compile/run + seed
   7+42 gate (README) — not done in this audit.
8. **Safety chain unspecified for hardware.** No documented
   hardware estop path, command timeout behaviour, or
   invalid-command handling at the driver (bridge drops invalid
   commands, but driver-side behaviour is unknown).

## Verification checklist (before any sim-to-real claim)

- [ ] Real hardware plugin named, versioned, and loaded with
      `sim:=false`; mock default removed or guarded.
- [ ] Measured hard stops + encoder zero/sign recorded; URDF
      limits updated from measurement, margin stated.
- [ ] Driver torque/current limit verified ≤ 1.40 N·m cap.
- [ ] Encoder feedback source/resolution/latency measured;
      stale-feedback behaviour tested.
- [ ] Suction actuator + vacuum sensor interface defined and
      tested; cube-name addressing removed from hardware path.
- [ ] Loop-closure computation location stated for hardware.
- [ ] Controller loop timing/jitter measured on target host;
      seed 7+42 gate passed on Jazzy/Harmonic host.
- [ ] Hardware estop + command-timeout behaviour demonstrated.
- [ ] Same controllers.yaml/topics on sim and hardware (diff
      shown); any change re-gated, never silent.

— Agent 20 (A20), 2026-12-27 Cairo. Static only; Nanolize BLOCKED/not used.

## Contract cross-check (verified vs unverified)

Verified in source (static read, 2026-12-27):
- `hardware_interface.json` v1 signals: `/delta/joint_cmd` Vector3d
  rad @20 Hz, `/delta/suction` StringMsg cube-name (sim only),
  `/delta/phase` StringMsg diagnostics, belt `track_cmd_vel` Double,
  joint position/velocity feedback 3x double, `joint_torque_cmd`
  3x double N·m. Torque cap 1.40 (0.52x3x0.90=1.404), PID
  8/0.55/1.2 clamp 0.03, suction cap 8 N / engage 28 mm.
- SPEC.md: ROS2 is a migration target, not a complete package;
  do not claim sim-to-real until same controllers/settings run
  through the hardware interface; torque cap 1.40 N·m; seed 7/42
  gates 6/6. Ownership: Dash/Team A ROS2 implementation,
  Barry/Team B hardware-interface prep/docs/verification.
- URDF plugin swap + shared controllers.yaml as above; README
  interface alignment to hardware_interface.json v1, joint angle
  limits undocumented there, 8 rad/s mirrors actuator model.

Unverified / TODO (owner → evidence that closes it):
- Real motor plugin (e.g. Dynamixel) is placeholder only
  (Team A → named plugin loaded `sim:=false`, device evidence).
- Joint angle limits undocumented in contract; URDF −0.9..1.9
  placeholder, SDF −0.35..1.45 narrower (Team B measure →
  hard-stop record; Team A apply).
- Joint velocity limit undocumented; 8 rad/s is a model value,
  not a documented hardware limit (Team B/A → measured limit).
- Effort interface: contract has `joint_torque_cmd`, URDF
  exposes position command only (Team A → effort path or
  documented position-only decision with driver cap evidence).
- Encoder type/resolution + velocity source placeholders in
  contract (Team B → measured values).
- Suction real actuator/sensor placeholder; cube-name addressing
  sim only (Team B → boolean/valve + sensor evidence).
- Estop/watchdog/command timeout absent in contract safety list
  (Team A/B → demonstrated hardware behaviour).
- Belt command IS bridged (bridge_node /delta/belt_cmd_vel →
  validated [-1,1] track_cmd_vel; README stale on this point).
  Joint feedback remains unbridged
  (Team A → bridged feedback topics + tests).
- Suction law defect #120/#124 noted in contract: do not use
  900/30 for hardware (Dash/A4 alignment + seed gate owed).
