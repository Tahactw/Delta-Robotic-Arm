# PD/PID metrics — Octave package (Agent 3, 2026-12-26 Cairo)

Status: **script Octave-verified by Dash** in GNU Octave 8.4.0
(2026-12-26, PR #196 comment 8097920542): exit 0, stdout
PID rms 0.0250059 final 0.0080 | PD rms 0.0265816 final 0.0125,
Dash-regenerated PNGs checker PASS (3000x1875, 300 dpi), titles
unclipped. Agent 3 did not run Octave. Committed graphs in
`graphs-A3/` are Python-rendered previews of the identical analytic
series (A4 standard, checker-PASS, wrapped unclipped titles);
Dash's Octave-regenerated PNG/CSV files were not attached to the
review comment, so they are not committed here — re-running
`octave --no-gui octave-pid-a/pid_pd_response.m` regenerates them
in place from the identical equations.

Definitions (unified): settling = last exit from 2%-of-step band
(null = still outside at end); final error = err(end), not
steady-state error; saturation = % samples at 1.40 N*m cap.

## Layer A — analytic regenerated (pid_pd_metrics.py equations)
Single joint, step 0.2 rad, disturbance 0.10 N*m, kp=8 kd=0.55,
cap 1.40, clamp ±0.03. No raw bench series exists in repo, so the
series is regenerated and labelled analytic — not measured.
Verified exact recompute (A2): PID RMS 0.0250059, PD 0.0265816.

| metric | PID ki=1.2 | PD ki=0 |
|---|---|---|
| error RMS (rad) | 0.025006 | 0.026582 |
| error mean abs (rad) | 0.013317 | 0.016960 |
| final error (rad) | 0.008 | 0.0125 |
| settling 2% (s) | null (never, integral cap 0.036 N*m) | null |
| overshoot % | 0 | 0 |
| torque RMS / peak (N*m) | 0.10888 / 1.40 | 0.10884 / 1.40 |
| integral abs tau (N*m*s) | 0.30319 | 0.30310 |
| saturation % | 0.0333 (1/3001 samples) | 0.0333 (1/3001) |

## Layer B — pid_compare bench (DIFFERENT plant/scenario, do not mix)
Instant step 0.24→0.44 rad, feedforward, payload mismatch
(`results/pid_compare.{json,csv}`, PID.md layer 1, A1/Dash data):

| case | overshoot % | settling 2% s | SS err mrad | RMS err mrad | peak/RMS tau N*m |
|---|---|---|---|---|---|
| PD no payload | 0.00 | 0.295 | 0.00 | 22.46 | 1.40/0.134 |
| PD 50 g | 1.20 | 0.251 | -2.40 | 22.38 | 1.40/0.153 |
| PID no payload | 0.96 | 0.259 | -1.54 | 22.41 | 1.40/0.134 |
| PID 50 g | 2.03 | 1.194 | -3.18 | 22.45 | 1.40/0.153 |

## Layer C — measured Gazebo seed gates (PID.md, Dash gate 2026-12-26)
PID seed7 6/6 33.6 s; PD seed7 6/6 33.6 s; PID seed42 6/6 33.6 s;
**PD seed42 missing** (interrupted by VM restart, not claimed).
Raw logs lost in VM restart; numbers attributed to Dash's gate
record, not re-measured here.

## Fix included
`pid_pd_metrics.py` log mode: flattened 3-joint timestamps made
dt ~1/3 and understated torque integral ~3x (A2 review). Fixed:
true row dt + per-joint trapezoidal integral; regression test
added (10/10 pass). No measured torque claim until Dash re-runs
log mode on real logs.
