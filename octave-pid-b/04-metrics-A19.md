# PD/PID metrics table — Agent 19 (octave-pid-B, Issue #188)

Existing Delta project data only. No new Gazebo simulation (HOLD). Every
number traces to the source path/field named in its row or to the GNU
Octave computation below. Absent metrics are explicit `not-measured`.

## Measured (Gazebo reference runs, current plugin = PID ki=1.2)

| Metric | Controller | Scenario/seed | Value | Unit | Source |
|---|---|---|---|---|---|
| Sorted / verified | PID | seed 7 | 6 / 6 | cubes | `gazebo-dynamic/results/run_result_seed7.json` fields `sorted`, `verified`, `cubes` |
| Sorted / verified | PID | seed 42 | 6 / 6 | cubes | `gazebo-dynamic/results/run_result_seed42.json` fields `sorted`, `verified`, `cubes` |
| Sim time | PID | seed 7 | 33.55 | s | `run_result_seed7.json` field `sim_time` |
| Sim time | PID | seed 42 | 33.65 | s | `run_result_seed42.json` field `sim_time` |
| Torque RMS (all joints) | PID | seed 7 | 0.261871 | N·m | Octave from `control_log_seed7.csv` columns `tau0..tau2` |
| Torque RMS (all joints) | PID | seed 42 | 0.266006 | N·m | Octave from `control_log_seed42.csv` columns `tau0..tau2` |
| Torque peak | PID | seed 7 / 42 | 1.400000 / 1.400000 | N·m | Octave, same columns; equals plugin cap 1.40 |
| Saturation share | PID | seed 7 | 0.901761 | % samples | Octave, `abs(tau) >= 1.40` |
| Saturation share | PID | seed 42 | 0.867174 | % samples | Octave, `abs(tau) >= 1.40` |
| Closure error mean / max | PID | seed 7 | 0.274808 / 2.704360 | mm | Octave from `control_log_seed7.csv` column `closure_mm` |
| Closure error mean / max | PID | seed 42 | 0.279714 / 2.901520 | mm | Octave from `control_log_seed42.csv` column `closure_mm` |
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

Octave cross-check of steady-state values from the same inputs
(kp=8.0, ki=1.2, integral clamp 0.03, disturbance 0.10 N·m):
PD final error = 0.10/8 = 0.012500 rad; integral authority =
1.2*0.03 = 0.036000 N·m; PID final error = (0.10-0.036)/8 =
0.008000 rad. Matches JSON exactly.

## Octave computation

GNU Octave 8.4.0, run from repo root against committed CSVs:

```octave
for seed = [7, 42]
  f = sprintf("gazebo-dynamic/results/control_log_seed%d.csv", seed);
  d = dlmread(f, ",", 1, 0);
  t = d(:,1); tau = d(:,5:7); closure = d(:,13);
  printf("seed %d rows %d t_end %.3f\n", seed, rows(d), t(end));
  printf("  torque_rms_nm %.6f torque_peak_nm %.6f saturation_pct %.6f\n", ...
    sqrt(mean(tau(:).^2)), max(abs(tau(:))), ...
    100*mean(abs(tau(:)) >= 1.40-1e-9));
  printf("  closure_mm mean %.6f max %.6f\n", mean(closure), max(closure));
end
kp=8.0; ki=1.2; clamp_i=0.03; dist=0.10;
printf("analytic PD final err %.6f PID final err %.6f integral authority %.6f\n", ...
  dist/kp, (dist-ki*clamp_i)/kp, ki*clamp_i);
```

Output summary:

```text
seed 7 rows 3142 t_end 33.542
  torque_rms_nm 0.261871 torque_peak_nm 1.400000 saturation_pct 0.901761
  closure_mm mean 0.274808 max 2.704360
seed 42 rows 3152 t_end 33.648
  torque_rms_nm 0.266006 torque_peak_nm 1.400000 saturation_pct 0.867174
  closure_mm mean 0.279714 max 2.901520
analytic PD final err 0.012500 PID final err 0.008000 integral authority 0.036000
```

## Gaps (explicit)

- PD measured: `not-measured` — needs a ki=0 rebuild run (simulation
  HOLD; not run here).
- PID tracking error/settling/overshoot measured: `not-measured` —
  committed logs lack `qdes`; payload on/off split: `not-measured`.
- Analytic rows must not fill measured PID-B cells.

— Agent 19, 2026-12-26 18:20 Cairo (EET)
