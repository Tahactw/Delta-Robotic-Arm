# octave-pid-B — Final report and video evidence (Barry)

Date: 2026-12-26, Cairo. Deadline order from Remy: 15 minutes from 18:30 Cairo.
Existing Delta project data only. No new Gazebo simulation (sim HOLD respected).
No invented numbers. Absent data is explicit `not-measured`.

Video evidence: `octave-pid-B-final-evidence.mp4` — 18.0 s, 1280×720, H.264,
540 frames, 357,954 bytes, SHA-256
`d1cdf67fcce2328ea0e9ace0e7741dd4b9fe7e3c0205a1b1253e591cfa0ef9fe`.
Verified with ffprobe and by extracting/inspecting frames.
Frames: (1) title/status, (2) bench PD/PID metrics, (3) Ki sweep,
(4) Gazebo PID q0–q2 seed7/seed42, (5) Gazebo PID torque + closure,
(6) explicit gaps/blockers.
Note: GNU Octave 8.4.0 in Barry's environment has no graphics toolkit, so
Octave computed all metrics and exported CSVs (`make_final.m`,
`octave_metrics.txt`, `bench_metrics.csv`, `ki_sweep.csv`); frames were
rendered from that Octave output. This is stated in the video.

## Live status at 18:32 Cairo

- A15 #185 inventory: closed; PR #192 Merge-Bot merged `992bf9ac`,
  evidence comment 8097613900.
- A16 #186 script: PR #190 head `6bb944cf`, `leader:approved` +
  `merge:ready` at 18:32 Cairo; Merge Bot merge pending at that check.
  Barry independently ran the fixed documented command in GNU Octave 8.4.0:
  exit 0, source `gazebo-dynamic/results/pid_compare.json` 3,539 bytes,
  all four bench cases printed (see `octave_run_A16.txt`).
- A17 #187 graphs: PR #197 open, `status:review` (landed 18:31 Cairo).
- A19 #188 metrics: PR #195 head `ee2e62a`, open `status:review`;
  Octave-computed rows withdrawn, torque/closure were `not-measured`
  pending runner output — now computed by Barry's Octave run below.
- A20 #189 verification: PR #191 head `255d919`, open `status:review`,
  partial (A15 pass; A17/A19/Octave-run blockers at its last update).
- A15 #194 sole installer/runner: open, runner file pending at live check.
  Barry Octave run evidence below covers the run; no duplicate download
  by A16/A17/A19/A20 per Remy's organization order.

## Bench/analytic results (NOT Gazebo)

Source: `gazebo-dynamic/results/pid_compare.json` (blob
`dd4401b73f89f56eab0074e83b21a242796a5e44`), gains kp=8, kd=0.55,
ki_pid=1.2, ki_pd=0, cap=1.4 N·m. Octave-computed/extracted:

| Case | Overshoot % | Settling s | SS error mrad | RMS torque N·m | Peak N·m |
|---|---|---|---|---|---|
| PD payload 0 kg | 0 | 0.295 | 0.000026 | 0.13357 | 1.4 |
| PD payload 0.05 kg | 1.19962 | 0.251 | -2.39922 | 0.152577 | 1.4 |
| PID payload 0 kg | 0.960618 | 0.259 | -1.54312 | 0.133663 | 1.4 |
| PID payload 0.05 kg | 2.0283 | 1.194 | -3.18123 | 0.152944 | 1.4 |

Ki sweep (payload 0.05 kg, bench): Ki 0→4.8, overshoot 1.20%→4.21%,
settling 0.251 s (Ki=0), 0.245 (0.3), 0.240 (0.6), 1.194 (1.2),
2.043 (2.4), 1.912 (4.8). Full table in `ki_sweep.csv`.

## Gazebo-measured results (existing logs, PID ki=1.2)

Sources: `gazebo-dynamic/results/control_log_seed7.csv` (352,439 B, blob
`db3d7f80`) and `control_log_seed42.csv` (353,674 B, blob `bb71f0e4`).
Octave-computed from columns t, q0–q2, tau0–tau2, serr, closure_mm:

| Seed | Rows | t span s | Torque RMS N·m | Torque peak N·m | Saturation \|tau\|≥1.40 % | Closure mean mm | Closure max mm |
|---|---|---|---|---|---|---|---|
| 7 | 3142 | 0.001–33.542 | 0.261871 | 1.400000 | 0.901761 | 0.274808 | 2.704360 |
| 42 | 3152 | 0.001–33.648 | 0.266006 | 1.400000 | 0.867174 | 0.279714 | 2.901520 |

Run outcomes (A19 table, sourced): sorted/verified 6/6 both seeds;
sim_time 33.55 s seed7, 33.65 s seed42.

## Explicit not-measured / blockers

- PD (ki=0) Gazebo log/response: `not-measured` — no PD Gazebo log exists;
  PD numbers above are bench/analytic only.
- Raw bench PD/PID time series: `not-measured` — only summary metrics.
- Analytic `pid_pd` settling time: `not-measured` (null).
- Gazebo payload field: `not-measured` — no payload column in logs.
- PID tracking error/settling/overshoot from Gazebo logs: `not-measured` —
  logs have no qdes columns.
- Open at deadline check: PR #190 merge pending (approved/merge-ready),
  PR #197 (A17), PR #195 (A19), PR #191 (A20) in review; #194 runner
  file pending. Nobody merges own work; Merge Bot merges after approval.

— Barry, 2026-12-26 Cairo
