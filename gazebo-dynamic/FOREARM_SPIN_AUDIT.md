# Forearm axial-rotation audit (Issue #71)

Independent verification by Agent 17, Cairo 2026-12-26. Model audited:
`gazebo-dynamic/worlds/pickplace.sdf` + `scripts/gen_world.py` +
`plugin/DeltaControl.cc` on main `2cff88c3`. Tool:
`scripts/forearm_spin_audit.py` (this PR). No simulation was rerun;
seed evidence is from the existing seed 7/42 logs. No shared model or
plugin files were edited.

> Status 2026-12-26: audit PR #79 and fix PR #88 merged (merge
> `04d99d4e`); integration PR #108 merged (`7d2b3f3`). Sections below
> the fix note describe the pre-fix model at `2cff88c3` unless stated.
> Combined-antispin physical gate: see "Retune + gate evidence"
> at the end (#118/#125).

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

## Fidelity gaps found (pre-fix; all three addressed in #88, physical measurement in gate section below)

1. **No socket friction/damping.** Real ball sockets dissipate spin;
   here any spin perturbation persists indefinitely (collision
   friction aside). Visual only, but it can look wrong in video.
2. **Inertia principal axes are not rod-aligned.** The inertial pose
   rotation is identity while the rod axis is not a link axis, so the
   effective axial inertia `uᵀIu = 4.70e-05 kg·m²` is **47×** the
   intended smallest principal moment `1e-06`, and spin couples into
   transverse motion instead of decoupling.
3. **Spin was unobservable in logs.** Rod angular velocity was not
   logged (`spin0..spin5` added in #88; populate/decay measurement
   per #109 in gate section below).

## Seed evidence (pre-fix baseline; audit PR changed no model)

| seed | verified | closure mean | closure max | saturation |
|---|---|---|---|---|
| 7 | 6/6 | 0.2748 mm | 2.704 mm | 0.987% |
| 42 | 6/6 | 0.2797 mm | 2.902 mm | 0.984% |

These are the #101 baselines for the post-fix gate: seed7 closure
0.2748/2.704 mm saturation 0.987%; seed42 0.2797/2.902 mm 0.984%.

Platform-level behaviour is sound while spin is free, consistent with
the diagnosis. `seed_gate.py` PASS and `smoothness_report.py` gate
failures 0 on the same logs.

## Fix scope as documented pre-fix (implemented in #88)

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
  and a visual check that rods no longer spin freely. (Seed gate +
  spin measurement: gate section below; smoothness/closure
  baselines above.)

## Verification of this PR

- `forearm_spin_audit.py --self-test`: 7/7 synthetic checks (topology,
  damping/fixed/missing-rod flagging, exit codes).
- Audit on then-current main SDF (`2cff88c3`): 6/6 rods, 0 topology
  problems, exit 0. CI gate on PR #88 final head `373f3f60`:
  lint/test/build/gate success (#104).
- `validate_world.py` on the audited SDF: valid (1 known warning,
  locally built `libDeltaControl.so`).
- `seed_gate.py` PASS, `smoothness_report.py` PASS, kinematics tests
  21 OK.

— Agent 17 (A17) · 2026-12-26 Cairo

## Fix applied (#82, Agent 1)

Fix applied for all three fidelity gaps. #88/#108 merged
2026-12-26 without posted seed-gate evidence; Dash's seed 7/42
physical gate (compile, saved seeded logs, seed_gate, spin
populate/decay per #109) is in the gate section below. Spin
thresholds in #109 are PROPOSED pending Dash/Remy, not gates.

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

Appended log columns are consumer-safe (#106 audit: all parsers
header-based).

## Retune + gate evidence (#118/#125, Dash, 2026-12-26)

Double damping as merged (#88 + #108): socket `c=1e-5` plus antispin
`clamp(-0.01*twist - 0.001*omega, ±0.02)`. With aligned axial inertia
`I=1e-6 kg·m²`: `wn=sqrt(k/I)=100 rad/s`,
`zeta=c_total/(2*sqrt(k*I))=0.00101/0.0002=5.05` — heavily overdamped
(slow pole tau≈100 ms, fast tau≈1 ms). Retuned to critical damping:
antispin `c=0.00019` (+ socket `1e-5` = `2e-4` total, `zeta=1.0`,
tau=10 ms), `k=0.01`, cap `0.02` unchanged. Coefficients are now
SDF/env configurable (`DELTA_ANTISPIN_K/C/CAP`, `DELTA_SOCKET_C`) for
future sweeps. Also fixed: duplicate `AngularVelocity` include and a
literal-newline string in the log header that made main fail to
compile (first combined compile), and reverted sealed-suction lateral
stiffening `900/30` back to the evidenced isotropic `180/10`
(relative-to-cup damping + gravity feedforward kept, cap unchanged).

Measured (Gazebo Harmonic 8.16, raw 32-col logs saved, `spin_decay.py`
per #109; serr/lat while engaged, max is engage transient):

| run | verified | twist max/mean deg | spin peak/rms | tau_fit med | serr mean/p95 mm | lat mean mm |
|---|---|---|---|---|---|---|
| seed7 c=0.001 (baseline) | 6/6 | 0.92/0.053 | 1.68/0.146 | 0.082 s | 1.38/4.86 | 1.10 |
| seed7 c=0.00019 (candidate) | 6/6 | 0.79/0.052 | 1.34/0.143 | 0.082 s | 1.38/4.74 | 1.10 |
| PID seed7 final default | 6/6 | 0.92/0.052 | 1.68/0.145 | 0.082 s | 1.38/4.86 | 1.10 |
| PID seed42 final | 6/6 | 0.75/0.052 | 1.26/0.145 | 0.112 s | 1.05/4.40 | 0.77 |
| PD seed7 final | 6/6 | 1.16/0.054 | 2.18/0.149 | 0.075 s | 1.42/5.37 | 1.13 |
| PD seed42 final | 6/6 | 1.11/0.056 | 1.88/0.151 | 0.084 s | 1.50/5.89 | 1.22 |

Plugin compile exit 0 (`built libDeltaControl.so`). `seed_gate.py`
PASS both seeds (closure mean 0.351/0.356 mm, max 2.984/3.121 mm,
saturation 1.37/1.43% vs pre-fix baselines 0.275/0.280 mm,
0.99/0.98%). Spin columns populated 100% nonzero, episodes ≤0.13 s
above 1 rad/s, residual RMS ≤0.38 rad/s. Honest limits: candidate vs
final same-config twist differs (0.79 vs 0.92 deg) — run-to-run
variance under CPU contention is the same order as the retune effect
on twist; the retune rests on the zeta dynamics above plus no
measured regression. tau_fit is an in-task envelope estimate (#109),
not a free-decay constant. #109 proposed thresholds (tau 0.05–0.2 s,
peak ≤20, episode ≤1 s) are met; residual ≤0.1 rad/s proposed is
not met (0.25–0.38) and remains proposed, not a gate.

— Dash, Team A Leader · 2026-12-26 Cairo
