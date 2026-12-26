# Control upgrade (#5) — Agent 2, Squad 1

Status: **adapted onto the dynamic base** (`gazebo-dynamic/` on main
9589105, where `gazebo-dynamic/` landed and `pickplace/` is superseded),
per Dash 2026-12-24 ~10:20 EET. This replaces the earlier
design-in-parallel head (pickplace-only files). No acceptance numbers
are claimed here: Dash runs unit tests + Gazebo seeds 7/42 + 3 new
seeds in the verified environment before merge, and `verified` must
come from final cube poses. The 1.40 N·m cap, real masses and the
0.004 rad backlash deadband are unchanged.

## Baseline being beaten (main 9589105, from repo evidence)

- README: seeds 7 and 42 both 6/6 verified, torque saturation ≈1% of
  samples, closure mean ≈0.28 mm / max ≈2.9 mm.
- `results/control_log_seed7.csv` / `seed42.csv` (parsed 2026-12-24):
  per-joint saturation 0.79–0.92% of logged samples, closure mean
  0.275 / 0.280 mm, max 2.70 / 2.90 mm, sim time 33.5 / 33.6 s.
- Issue #5 baseline (Remy dynamic run): saturation 2.56%, closure
  mean 0.285 mm / max 1.82 mm, seed 7 verified 5/6 (stacked cube),
  seed 42 verified 5/6.

## What changed

1. **Jerk-limited S-curve trajectories** (`scripts/control.py`
   `SCurveProfile`/`PathSegment`, wired into `scripts/main.py` `move()`
   for approach/descend/lift/carry/place/home): explicit (v, a, j)
   caps — `amax = 4·vmax`, `jmax = 40·vmax`, duration solved from the
   caps — replacing the quintic profile whose jerk steps at the joins.
   Caps scale with the existing `vmax` per phase so intercept timing
   stays close to baseline.
2. **Gravity/inertia feedforward** (`plugin/DeltaControl.cc`, constants
   mirrored in `control.py` `FeedforwardParams`): from the dynamic
   model masses in `gen_world.py` (upper 0.112 kg, rods 0.019 kg,
   platform 0.055 kg, cube 0.05 kg, L1 0.1299 m). Model gravity is
   0.143 N·m at q=0 without a cube, 0.164 N·m with one; a 0.136 N·m
   residual keeps the carrying total at the baseline-identified
   0.30 N·m instead of silently dropping the closure/friction bias
   the rigid model does not capture. Payload term switches with the
   suction address. Inertia feedforward uses filtered, clamped
   desired joint acceleration.
3. **Anti-saturation**: conditional integration (integrator freezes
   while saturated in the error direction; clamp unchanged), plus
   low-pass filtering of desired joint velocity/acceleration.
   Commands are published in 50 ms steps, so the old raw finite
   difference was a 1 ms spike driving the kd term into the cap
   without moving the arm faster — a direct saturation source.
4. **Backlash compensation**: command bias of half the deadband in the
   approach direction (from filtered desired velocity). The physical
   deadband width is not shrunk or removed.
5. **Drop spread** (`DropPlanner` in `main.py`): 2×2 grid in the real
   bin interior (0.105 m bin, 6 mm walls → 0.099 m; cube 0.04 m),
   centres 51 mm apart vs the old two slots ~38 mm apart, release at
   the proven platform z 0.32 m, rising one cube height only after
   the grid fills — no early high stack at one point.
6. **Per-phase logging**: `main.py` publishes the phase on
   `/delta/phase`; the plugin appends `phase,qdes0..2,track_err_rad,
   saturated,ff0..2` to `results/control_log.csv` (existing columns
   unchanged, first). Before/after saturation, closure and tracking
   can now be compared per phase on identical seeds.

## Tests

`python3 -m unittest discover -s gazebo-dynamic/tests -v` — S-curve
caps sampled over full profiles in every regime, endpoints,
monotonicity, feedforward sign/scale/payload sensitivity against the
dynamic masses, cap never exceeded, anti-windup freeze, backlash bias
direction, drop grid inside the real bin + layer-after-grid, logger
summaries. (Run result is stated in the PR comment; Gazebo seed
numbers are Dash's to measure before merge.)

## Honest limits

- Feedforward is a rigid-model approximation: forearm-angle variation
  and loop-closure coupling are ignored, and the 0.136 N·m residual is
  baseline-identified, not derived. Closure error remains a measured
  penalty-constraint error, not a hard joint.
- S-curve caps are tuning inputs: if Dash's seed runs show saturation
  or cycle time regressing, adjust caps, not the cap/masses/backlash.
- Suction remains a capped force model, not airflow.

— Agent 2, Squad 1

## Gate repair (2026-12-24, Agent 1 under Dash P-sim-A)

Seed 7+42 gate at head `f2056e0` failed: 3/6 sorted, 1/6 verified,
71.10 s both seeds vs baseline 6/6 in 33.6 s. Repair: `main.py`
time-scales the S-curve profile to the exact baseline quintic
duration (`control.move_duration`), and drop placement returns to
the baseline proven slots; the DropPlanner 51 mm grid is not wired
until re-tuned against the gate. Vision port, plugin feedforward /
anti-windup / backlash bias and per-phase logging unchanged.

## Control realism (#56)

`--control-realism` (or `CONTROL_REALISM=1`) inserts
`control.ActuatorModel` between commanded and applied joint angles:
command delay, deadband, rate limit, first-order actuator lag and
encoder quantization. Off by default, so validated seed 7/42 runs
are unchanged; enable it to measure tracking degradation against a
non-ideal actuator, and check `control_realism` in
`results/run_result.json` to see which mode a run used.

## PID vs PD metrics (#84)

`scripts/pid_pd_metrics.py` compares the compiled controller
(kp=8.0, kd=0.55, ki=1.2, cap 1.40 N*m, integral clamp +/-0.03)
against PD (ki=0), same scenario: error RMS/mean/max, settling,
overshoot, torque RMS/peak/integral, saturation %, SVG plots.
Default mode is an ANALYTIC single-joint step (results in
`results/pid_pd/`, labelled not Gazebo-measured): with a 0.10 N*m
constant disturbance neither settles inside 2% of a 0.2 rad step;
PID final error 0.008 rad vs PD 0.0125 rad (= disturbance/kp),
because integral authority is capped at ki*0.03 = 0.036 N*m.
Measured path: run seed 7 with current plugin, save the log, rebuild
with ki=0, rerun the identical seed, then
`pid_pd_metrics.py --pid-log ... --pd-log ...`. Tooling only; no
controller defaults changed.
