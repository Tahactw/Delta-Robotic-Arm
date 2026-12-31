# PID vs PD comparison (PID-A, issue #73)

Question (Remy/Taha): run PID against PD on the same Delta
`gazebo-dynamic` scenario, documented tuning, with and without
payload, metrics error / settling / overshoot / torque, seed gates.

## Tuning (identical except ki)

The shipped controller was already PID: `kp=8, kd=0.55, ki=1.2`,
integral clamp ±0.03, conditional-integration anti-windup, gravity/
inertia feedforward, backlash bias, hard cap 1.40 N·m. PID-A makes the
gains SDF-configurable (`kp/kd/ki` plugin params, defaults unchanged;
`DELTA_KP/DELTA_KD/DELTA_KI` env in `gen_world.py`, unset = default
world byte-identical). **PD = same everything, `ki=0`** (`DELTA_KI=0`).
That isolates the integral term; no other knob moves.

ki sweep on the step bench below (payload 50 g): ki 0 / 0.3 / 0.6 /
1.2 / 2.4 / 4.8 → overshoot 1.20 / 1.41 / 1.62 / 2.03 / 2.80 / 4.21 %,
2% settling 0.251 / 0.245 / 0.240 / 1.194 / 2.043 / 1.912 s. Larger ki
only adds overshoot and a long integral-unwind tail on a step; the
shipped 1.2 is kept for the Gazebo comparison because it is the
validated gain, not because the bench prefers it.

## Layer 1 — deterministic step bench (`scripts/pid_compare.py`)

Single joint, inertia/gravity from `FeedforwardParams`, damping 0.02,
friction 0.011, ff computed for no payload (payload = model mismatch),
instant step 0.24→0.44 rad, 3 s @ 1 ms. An instant step is harsher
than the S-curve trajectories in Gazebo; treat as a controller bench,
not a cycle prediction. Data: `results/pid_compare.{json,csv,png}`.

| case | overshoot % | settling 2% s | SS err mrad | RMS err mrad | peak τ N·m | RMS τ N·m | sat % |
|---|---|---|---|---|---|---|---|
| PD, no payload | 0.00 | 0.295 | 0.00 | 22.46 | 1.40 | 0.134 | 0.03 |
| PD, 50 g | 1.20 | 0.251 | −2.40 | 22.38 | 1.40 | 0.153 | 0.03 |
| PID, no payload | 0.96 | 0.259 | −1.54 | 22.41 | 1.40 | 0.134 | 0.03 |
| PID, 50 g | 2.03 | 1.194 | −3.18 | 22.45 | 1.40 | 0.153 | 0.03 |

Reading: with exact ff (no payload) PD has zero SS error and no
overshoot; the integral only winds up during the step and must unwind,
costing overshoot. With payload mismatch PD settles fast with a
−2.4 mrad SS offset (gravity assists +q, ff under-compensates); PID
does not beat it inside 3 s — integral clamp ±0.03 caps its authority
at 0.036 N·m and the unwind tail dominates settling. Torque is
identical for practical purposes (peak = cap for 1 ms at the step).

## Layer 2 — Gazebo same-scenario seed gates

Seeds 7 and 42, 6 cubes, belt 0.10, for PD (`DELTA_KI=0`) and PID
(default), metrics from `control_log.csv` split by suction on/off
(payload / no payload), verified from `run_result.json`.
Measured 2026-12-26 (Dash gate, Gazebo Harmonic 8.16, antispin +
sealed suction on for after runs; verified from run_result.json):

| run | verified | sim s |
|---|---|---|
| PID seed 7 (before antispin/sealed) | 6/6 | 33.6 |
| PID seed 7 (after) | 6/6 | 33.6 |
| PD seed 7 (after) | 6/6 | 33.6 |
| PID seed 42 (after) | 6/6 | 33.6 |
| PD seed 42 (after, rerun 2026-12-26, issue #147) | 6/6 | 33.6 |

Forearm twist (max over 6 rods, logged rod_twist_max_deg) seed 7:
before max 180.0° / mean 123.2° → after max 35.8° / mean 14.3°.
Cube lateral offset from cup while suction engaged (cube_lat_mm):
before max 39.19 mm / mean 6.09 mm → after max 34.47 mm /
mean 3.93 mm (max is the engage transient; mean is the slide metric).
Raw control logs were in /tmp and lost in the VM restart; summary
numbers above are from the gate run output.

PD seed 42 rerun (issue #147, 2026-12-26, Dash gate): main
`075c97f` test-merged with PR #182 (plugin log-header compile fix;
main does not compile without it — no merge bypass, this evidence
lands after #182). Plugin built, `DELTA_KI=0` (log: gains kp=8
kd=0.55 ki=0), antispin + sealed suction on, Gazebo Harmonic
8.16.0, video on. `run_result.json`: sorted 6/6, verified 6/6,
sim 33.6 s, counts red/green/blue 2/2/2, error null. Engaged
(n=1180): serr mean 1.1 mm / p95 3.4 mm / max 35.1 mm (engage
transient); cube_lat_mm mean 0.75 mm / p95 2.94 mm / max
34.96 mm. rod_twist_max_deg mean 0.056° / max 0.955°; per-rod
axial spin p95 ≤0.28 rad/s. Torque saturation 0.78%, closure
mean 0.34 mm / max 2.93 mm. First attempt under three parallel
gate sims timed out at 4/6 (sim 71.1 s, vision pacing starved);
rerun passed — gate runs must not share the VM.

## Honest limits

- Bench is one joint, no loop-closure coupling, instant step.
- Gazebo payload split is by suction-addressed phase, the same
  switch the plugin ff uses; cube mass is the validated 50 g.
- Default gains unchanged: this PR adds configurability + evidence,
  it does not retune the validated controller.

— Dash, Team A Leader

Reproducibility (#164, Agent 3, 2026-12-26): Layer 1 regenerated
from `scripts/pid_compare.py` on main 642c601 — `pid_compare.csv`,
`pid_compare.json` and `pid_compare.png` byte-identical to the
committed files, and the table above matches the json at the
printed rounding. `tests/test_pid_compare_repro.py` locks this in
(bench + ki sweep recomputed and compared exactly). Layer 2 above
remains measured (Dash gate), not regenerated; PD seed 42 still
interrupted/not claimed.
