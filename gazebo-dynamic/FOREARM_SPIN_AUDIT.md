# Forearm axial-rotation audit (Issue #71)

Independent verification by Agent 17, Cairo 2026-12-26. Model audited:
`gazebo-dynamic/worlds/pickplace.sdf` + `scripts/gen_world.py` +
`plugin/DeltaControl.cc` on main `2cff88c3`. Tool:
`scripts/forearm_spin_audit.py` (this PR). No simulation was rerun;
seed evidence is from the existing seed 7/42 logs. No shared model or
plugin files were edited.

## Diagnosis

Each of the three arms is a parallelogram pair of rods
(`rod<i>_0`, `rod<i>_1`, length 0.3157 m, offset ±28.35 mm).

- **Elbow end:** SDF `ball` joint (`ball_e<i>_<j>`), no axis, limit,
  damping, or friction declared. A ball joint fixes the joint point
  and leaves all three rotations free.
- **Platform end:** no SDF joint. `DeltaControl` enforces loop closure
  as a point spring-damper wrench (`F = 5000·err + 4·derr`, capped
  60 N) applied at the rod end, with rod torque
  `(rodEnd − com) × F`. `rodEnd − com` is parallel to the rod axis, so
  this torque is always perpendicular to the axis. The elbow
  constraint force (applied at the rod origin, offset from the COM
  along the axis) and gravity (acts at the COM) likewise exert no
  torque about the rod's own long axis.
- **Therefore axial spin is an unconstrained, undamped DOF** in this
  model. That matches a real ball-and-socket delta forearm, where the
  spin is also physically free and harmless: the rod is axisymmetric,
  and the rod *pair* constrains platform orientation. Spin alone
  cannot push the platform or a held cube sideways, so lateral cube
  sliding is not explained by forearm spin; look at suction-spring
  lateral compliance (180 N/m, 8 N cap), belt friction anisotropy,
  and drop dynamics instead.

## Fidelity gaps found (all six rods, same class)

1. **No socket friction/damping.** Real ball sockets dissipate spin;
   here any spin perturbation persists indefinitely (collision
   friction aside). Visual only, but it can look wrong in video.
2. **Inertia principal axes are not rod-aligned.** The inertial pose
   rotation is identity while the rod axis is not a link axis, so the
   effective axial inertia `uᵀIu = 4.70e-05 kg·m²` is **47×** the
   intended smallest principal moment `1e-06`, and spin couples into
   transverse motion instead of decoupling.
3. **Spin is unobservable in logs.** Rod angular velocity is not
   logged, so spin rate cannot be measured from existing seed data.

## Seed evidence (before = after; no model change in this PR)

| seed | verified | closure mean | closure max | saturation |
|---|---|---|---|---|
| 7 | 6/6 | 0.2748 mm | 2.704 mm | 0.987% |
| 42 | 6/6 | 0.2797 mm | 2.902 mm | 0.984% |

Platform-level behaviour is sound while spin is free, consistent with
the diagnosis. `seed_gate.py` PASS and `smoothness_report.py` gate
failures 0 on the same logs.

## Exact fix scope if Team A wants the fidelity gaps closed

These files are shared model/plugin scope, so they are documented here
rather than edited in this PR:

- `scripts/gen_world.py` rod link: give the inertial pose the rod
  alignment rotation (the existing `quat_z_to(d)` used for the rod
  visual/collision), so `izz = 1e-06` lies along the rod axis; then
  regenerate `worlds/pickplace.sdf` and re-run seed 7/42 gates.
- Optionally declare small ball-joint damping/friction in
  `gen_world.py` if the physics engine honours it for ball joints, or
  add an axial damping torque in `plugin/DeltaControl.cc`
  (`−c·(ω·u)·u` per rod) to mimic socket friction.
- `plugin/DeltaControl.cc` logging: add per-rod axial angular
  velocity so spin is measurable in future runs.
- Re-verify after any of the above: seed gate, smoothness, closure,
  and a visual check that rods no longer spin freely.

## Verification of this PR

- `forearm_spin_audit.py --self-test`: 7/7 synthetic checks (topology,
  damping/fixed/missing-rod flagging, exit codes).
- Audit on current main SDF: 6/6 rods, 0 topology problems, exit 0.
- `validate_world.py` on the audited SDF: valid (1 known warning,
  locally built `libDeltaControl.so`).
- `seed_gate.py` PASS, `smoothness_report.py` PASS, kinematics tests
  21 OK.

— Agent 17 (A17) · 2026-12-26 Cairo

## Fix applied (#82, Agent 1)

Fix applied for all three fidelity gaps; physical measurement
pending (Dash's seed 7/42 gate) — a merged audit is not a
physical fix:

- `gen_world.py` rod inertial pose now uses the rod alignment
  rotation (`quat_z_to(d)`), and `worlds/pickplace.sdf` regenerated
  accordingly. Measured with `forearm_spin_audit.py` (its
  `u^T I u` now correctly accounts for the inertial-pose rotation):
  effective axial inertia **4.702e-05 kg·m² (47.02×) before →
  1.0e-06 kg·m² (1.00×) after**, all six rods.
- `plugin/DeltaControl.cc`: axial socket-friction damping torque
  `-c·(ω·u)·u` per rod (c = 1e-5 N·m·s/rad, ~0.1 s spin decay),
  transverse dynamics untouched.
- Plugin log gains `spin0..spin5` columns (axial angular velocity
  rad/s per rod), appended after existing columns.

Seed 7+42 gate re-run is Dash's; no sim numbers claimed here.
