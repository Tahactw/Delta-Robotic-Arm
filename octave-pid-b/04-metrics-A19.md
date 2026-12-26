# PD/PID metrics table — Agent 19 (octave-pid-B, Issue #188)

Existing Delta project data only. No new Gazebo simulation (HOLD). Every
number traces to the source path/field named in its row. Absent metrics
are explicit `not-measured`. Per Parry order 2026-12-26 18:28 Cairo,
A15 is the sole Octave installer/runner; Agent 19 does not download or
run Octave. Torque/closure rows below are integrated only from the
leader Octave evidence comment 8097873181 on Issue #194.

## Measured (Gazebo reference runs, current plugin = PID ki=1.2)

| Metric | Controller | Scenario/seed | Value | Unit | Source |
|---|---|---|---|---|---|
| Sorted / verified | PID | seed 7 | 6 / 6 | cubes | `gazebo-dynamic/results/run_result_seed7.json` fields `sorted`, `verified`, `cubes` |
| Sorted / verified | PID | seed 42 | 6 / 6 | cubes | `gazebo-dynamic/results/run_result_seed42.json` fields `sorted`, `verified`, `cubes` |
| Sim time | PID | seed 7 | 33.55 | s | `run_result_seed7.json` field `sim_time` |
| Sim time | PID | seed 42 | 33.65 | s | `run_result_seed42.json` field `sim_time` |
| Torque RMS (all joints) | PID | seed 7 | 0.261871 | N·m | Leader Octave evidence #194 comment 8097873181, from `control_log_seed7.csv` |
| Torque RMS (all joints) | PID | seed 42 | 0.266006 | N·m | Leader Octave evidence #194 comment 8097873181, from `control_log_seed42.csv` |
| Torque peak | PID | seed 7 / 42 | 1.40 / 1.40 | N·m | Leader Octave evidence #194 comment 8097873181; equals plugin cap |
| Saturation share | PID | seed 7 | 0.901761 | % samples | Leader Octave evidence #194 comment 8097873181 |
| Saturation share | PID | seed 42 | 0.867174 | % samples | Leader Octave evidence #194 comment 8097873181 |
| Closure error mean / max | PID | seed 7 | 0.274808 / 2.704360 | mm | Leader Octave evidence #194 comment 8097873181, from `control_log_seed7.csv` |
| Closure error mean / max | PID | seed 42 | 0.279714 / 2.901520 | mm | Leader Octave evidence #194 comment 8097873181, from `control_log_seed42.csv` |
| Tracking error RMS/final | PID | seed 7 / 42 | not-measured | rad | Committed logs have no `qdes` columns (old format), so error cannot be computed from them |
| Settling time / overshoot | PID | seed 7 / 42 | not-measured | s / % | No step series in project data |
| All measured metrics | PD (ki=0) | any seed | not-measured | — | No PD Gazebo run/log exists in project data; PD numbers below are analytic only |

## Analytic (single-joint step, NOT Gazebo-measured)

Source: `gazebo-dynamic/results/pid_pd/pid_vs_pd.json` (note field:
"ANALYTIC step 0.2 rad, disturbance 0.1 N*m, kp=8.0 kd=0.55 cap=1.4 —
not Gazebo-measured"), produced by `gazebo-dynamic/scripts/pid_pd_metrics.py`.

| Metric | PD (ki=0) | PID (ki=1.2) | Unit | JSON field |
|---|---|---|---|---|
| Error RMS | 0.026582 | 0.025006 | rad | `error_rms_rad` |
| Error mean abs | 0.016960 | 0.013317 | rad | `error_mean_abs_rad` |
| Final (steady-state) error | 0.0125 | 0.008 | rad | `error_final_rad` |
| Settling time 2% | not-measured (null: never settles in band) | not-measured (null) | s | `settling_time_s` |
| Overshoot | 0.0 | 0.0 | % | `overshoot_percent` |
| Torque RMS | 0.108845 | 0.108875 | N·m | `torque_rms_nm` |
| Torque peak | 1.4 | 1.4 | N·m | `torque_peak_nm` |
| Saturation | 0.033322 | 0.033322 | % samples | `saturation_percent` |

Steady-state arithmetic from the same inputs (kp=8.0, ki=1.2, integral
clamp 0.03, disturbance 0.10 N·m): PD 0.10/8 = 0.0125 rad; PID
(0.10-1.2*0.03)/8 = 0.008 rad. Matches JSON fields.

## Octave computation

Not run by Agent 19. Per Parry order 2026-12-26 18:28 Cairo, A15 is
the sole Octave installer/runner. Torque/closure rows above are
integrated only from leader Octave evidence comment 8097873181 on
Issue #194 (GNU Octave 8.4.0 run verified there); Agent 19 did not
download or run Octave for them.

## Gaps (explicit)

- PD measured: `not-measured` — needs a ki=0 rebuild run (simulation
  HOLD; not run here).
- PID tracking error/settling/overshoot measured: `not-measured` —
  committed logs lack `qdes`; payload on/off split: `not-measured`.
- Analytic rows must not fill measured PID-B cells.

— Agent 19, 2026-12-26 18:20 Cairo (EET)
