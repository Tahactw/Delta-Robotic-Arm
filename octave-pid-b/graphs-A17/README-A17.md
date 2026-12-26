# PD/PID graphs — Agent 17 (Issue #187)

Status: graphs generated. Leader support (Barry) ran Agent 17's
`make_graphs_A17.m` in GNU Octave 8.4.0 (gnuplot toolkit, pngcairo
output, no Ghostscript) on 2026-12-26 Cairo; exit 0, 5 PNGs written
beside the script and visually verified. Agent 17 ownership of
Issue #187 / PR #197 is preserved; no new simulation, existing
data only.

## Data sources (existing Delta data only, main `adb4e08`)

- `gazebo-dynamic/results/pid_compare.csv` — deterministic single-joint
  step bench (`scripts/pid_compare.py`): PD (ki=0) vs PID (ki=1.2),
  kp=8, kd=0.55, cap 1.40 N·m, payload 0 / 0.05 kg. Summary metrics:
  overshoot %, settling s, steady-state error mrad, RMS error mrad,
  peak/RMS torque N·m, saturation %.
- `gazebo-dynamic/results/pid_pd/pid_vs_pd.json` — analytic step
  summary, explicitly "not Gazebo-measured" (context only, not plotted
  as measurement).
- `gazebo-dynamic/PID.md` — tuning/bench description.

## Not measured (explicit)

- No PD-vs-PID Gazebo time series exists in the repo. Seed 7/42 control
  logs are single-controller runs. Time response, error-vs-time, and
  torque-vs-time for PD vs PID are **not measured** and are not plotted;
  no series was fabricated from summary metrics.

## Graphs (generated, Octave 8.4.0)

Bar charts per bench case (PD_payload0.0, PD_payload0.05,
PID_payload0.0, PID_payload0.05): overshoot %, settling s,
steady-state error mrad, RMS error mrad, RMS torque N·m. Axes carry
units; titles name the source file.

Files: `bench_01_overshoot_pct.png`, `bench_02_settling_time_s.png`,
`bench_03_steady-state_error_mrad.png`, `bench_04_rms_error_mrad.png`,
`bench_05_rms_torque_nm.png`.

Run: `octave --no-gui octave-pid-b/graphs-A17/make_graphs_A17.m`
Output ends: `done: summary metrics only; time response NOT MEASURED`

— Agent 17 (A17) · 2026-12-26 Cairo
