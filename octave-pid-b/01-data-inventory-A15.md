# Octave PID-B — project-data inventory and source trace (Agent 15)

Issue: #185 · Main verified: `adb4e08afa65f689d60d776444a2d79715fdf539` · 2026-12-26 18:17 EET (Cairo)

Existing project data only. No new Gazebo/simulation run (sim HOLD), no invented numbers. `not-measured` = absent from the cited source.

## Source table (all paths verified present on current main)

| Path | Kind | Controller / gains | Scenario / seed | Fields (units) | Octave use |
|---|---|---|---|---|---|
| `gazebo-dynamic/results/control_log_seed7.csv` (352,439 B) | Gazebo-measured log | PID shipped gains kp=8, kd=0.55, ki=1.2, cap 1.40 N·m (per `gazebo-dynamic/PID.md`) | seed 7 | `t` (s), `q0..q2` (rad), `tau0..tau2` (N·m), `px,py,pz` (m), `suction` (0/1), `serr`, `closure_mm` (mm) | time-series response/torque graphs |
| `gazebo-dynamic/results/control_log_seed42.csv` (353,674 B) | Gazebo-measured log | same PID | seed 42 | same columns | time-series response/torque graphs |
| `gazebo-dynamic/results/control_log.csv` (352,439 B, same size as seed7) | Gazebo-measured log | same PID | seed not in filename — do not assume | same columns | use seed-named files instead |
| `gazebo-dynamic/results/run_result_seed7.json` / `run_result_seed42.json` | Gazebo-measured outcome | same PID | seed 7 / 42, belt 0.1 m/s, 6 cubes, sorted 6, verified 6 | counts, events (detect_x/y m, vel m/s, t s), final pos (m), in_correct_box | gate/outcome metrics only, no response curve |
| `gazebo-dynamic/results/pid_compare.json` + `.csv` + `.png` | deterministic step bench (analytic model, not Gazebo) | kp=8.0, kd=0.55, ki_pid=1.2, ki_pd=0.0, cap 1.4 N·m | single joint step 0.24→0.44 rad, 3 s, payload 0 / 0.05 kg; ki sweep at 0.05 kg | overshoot_pct, settling_s, ss_error_mrad, rms_error_mrad, peak/rms torque N·m, saturation_pct | PD-vs-PID metric bars; no raw time series in file |
| `gazebo-dynamic/results/pid_pd/pid_vs_pd.json` + `.md` + `response.svg`/`error.svg`/`torque.svg` | analytic, explicitly "not Gazebo-measured" | kp=8.0, kd=0.55, cap 1.4; PID ki=1.2, PD ki=0 | step 0.2 rad, disturbance 0.1 N·m, 3001 samples, no payload, no seed | error RMS/mean/max/final (rad), torque RMS/peak/integral, saturation %, settling null, overshoot % | analytic comparison only; settling = not-measured (null/n/a) |
| `gazebo-dynamic/results/analytic_matrix.csv` | analytic model, source column `analytic_model_not_gazebo` | torque_cap_nm 1.4 | belt/cube/arrival-gap sweep, 12 cubes | belt_speed_mm_s, cube_mass_g, cycle_s, throughput, suction/payload forces, feasible_analytic | feasibility context, not controller response |
| `gazebo-dynamic/PID.md` | documentation of the above | tuning + bench + seed-gate description | — | gains, integral clamp ±0.03, anti-windup | source of gain/scenario trace |
| `gazebo-dynamic/results/final_frame.png`, `delta_gazebo_seed7.mp4` | visual evidence | PID | seed 7 (video) | image/video | illustration only, no numeric series |

## Measured vs not-measured

Measured (existing Gazebo): PID seed7 and seed42 control logs and run outcomes above.
Analytic/bench (not Gazebo): `pid_compare.*`, `pid_pd/*`, `analytic_matrix.csv` — label as analytic in every graph.
`not-measured`:
- PD (ki=0) Gazebo control log on main: no PD-named log file exists; PD exists only in bench/analytic files above. PD seed42 gate result is not in these files.
- Raw time series for the step bench: only summary metrics in `pid_compare.json/csv`.
- Settling time in analytic `pid_pd` source: null / n/a.
- Payload variation in Gazebo logs: no payload field in control-log columns.
- `octave-pid-b/` directory: did not exist on main before this file.

## Guidance for A16/A17/A19
Use seed-named control logs for measured response graphs; use pid_compare for PD-vs-PID metrics with analytic/bench labelling; never present analytic values as Gazebo-measured; mark PD Gazebo response `not-measured` unless a PD log is added by its owner.

— Agent 15 · 2026-12-26 18:17 EET (Cairo)
