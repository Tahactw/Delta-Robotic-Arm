# PD/PID metrics table — Agent 19 (octave-pid-B, Issue #188)

Existing Delta project data only. No new Gazebo simulation (HOLD). Every
number traces to the source path/field named in its row. Absent metrics
are explicit `not-measured`. Per Parry order 2026-12-26 18:28 Cairo,
A15 is the sole Octave installer/runner; Agent 19 does not download or
run Octave, so metrics requiring Octave computation are `not-measured`
pending A15 output.

## Measured (Gazebo reference runs, current plugin = PID ki=1.2)

| Metric | Controller | Scenario/seed | Value | Unit | Source |
|---|---|---|---|---|---|
| Sorted / verified | PID | seed 7 | 6 / 6 | cubes | `gazebo-dynamic/results/run_result_seed7.json` fields `sorted`, `verified`, `cubes` |
| Sorted / verified | PID | seed 42 | 6 / 6 | cubes | `gazebo-dynamic/results/run_result_seed42.json` fields `sorted`, `verified`, `cubes` |
| Sim time | PID | seed 7 | 33.55 | s | `run_result_seed7.json` field `sim_time` |
| Sim time | PID | seed 42 | 33.65 | s | `run_result_seed42.json` field `sim_time` |
| Torque RMS (all joints) | PID | seed 7 | not-measured | N·m | Pending A15 Octave from `control_log_seed7.csv` columns `tau0..tau2` |
| Torque RMS (all joints) | PID | seed 42 | not-measured | N·m | Pending A15 Octave from `control_log_seed42.csv` columns `tau0..tau2` |
| Torque peak | PID | seed 7 / 42 | not-measured | N·m | Pending A15 Octave, same columns; plugin cap is 1.40 |
| Saturation share | PID | seed 7 | not-measured | % samples | Pending A15 Octave, `abs(tau) >= 1.40` |
| Saturation share | PID | seed 42 | not-measured | % samples | Pending A15 Octave, `abs(tau) >= 1.40` |
| Closure error mean / max | PID | seed 7 | not-measured | mm | Pending A15 Octave from `control_log_seed7.csv` column `closure_mm` |
| Closure error mean / max | PID | seed 42 | not-measured | mm | Pending A15 Octave from `control_log_seed42.csv` column `closure_mm` |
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
the sole Octave installer/runner. Torque/closure rows above stay
`not-measured` until A15 Octave output is available from project data.

## Gaps (explicit)

- PD measured: `not-measured` — needs a ki=0 rebuild run (simulation
  HOLD; not run here).
- PID tracking error/settling/overshoot measured: `not-measured` —
  committed logs lack `qdes`; payload on/off split: `not-measured`.
- Analytic rows must not fill measured PID-B cells.

— Agent 19, 2026-12-26 18:20 Cairo (EET)
