# octave-pid-B — A20 independent verification (Issue #189)

Assignment: ASSIGN octave-pid-B r1, Parry, 2026-12-26 18:16 Africa/Cairo.
Delta only. English only. Sim HOLD: no new Gazebo simulation was run.
No invented numbers; absent data is marked `not-measured`.

## Verdict per piece

| Piece | Verdict | Evidence |
|---|---|---|
| A15 inventory (#185) | **blocked** | Issue open, no merged `octave-pid-b/` inventory on main (directory absent on main at check time). Pending dependency: A15 piece landing. |
| A16 Octave script (#186, PR #190) | **pass, with run blocker** | Script read on branch `agent16-octave-pid-b`; see checks below. Octave is unavailable on this VM (`which octave octave-cli` empty), so a live Octave rerun is `not-measured` here — exact blocker, same as A16 disclosed. |
| A17 graphs (#187) | **blocked** | Issue open, no graphs merged/available to verify labels against. Pending dependency: A17 piece landing. Graph labels: `not-measured`. |
| A19 metrics (#188) | **blocked** | Issue open, no metrics table merged/available. Pending dependency: A19 piece landing. Metrics below are my independent recomputation from source data, not A19's table. |

## A16 script checks (independent)

Source trace: script reads only existing project data
`gazebo-dynamic/results/pid_compare.json` (PID-A bench, Delta #73) and
cites `gazebo-dynamic/PID.md`. No Gazebo, no new simulation, no
hard-coded metric values in the script — values are extracted from the
JSON at run time. Absent file/case/field and absent time series are
printed as `not-measured`, never fabricated. Units in the script match
the JSON field names: overshoot %, settling s, ss/rms error mrad,
peak/rms torque N*m, saturation %.

Independent recomputation from `pid_compare.json` on main
(gains kp=8, kd=0.55, ki_pid=1.2, ki_pd=0, cap=1.4 N*m):

| Case | Overshoot % | Settling s | SS error mrad | Peak torque N*m |
|---|---|---|---|---|
| PD payload 0 kg | 0.00 | 0.295 | 0.00 | 1.40 |
| PD payload 0.05 kg | 1.20 | 0.251 | -2.40 | 1.40 |
| PID payload 0 kg | 0.96 | 0.259 | -1.54 | 1.40 |
| PID payload 0.05 kg | 2.03 | 1.194 | -3.18 | 1.40 |

These match the documented bench values; peak torque sits at the
1.40 N*m cap in all four cases. Per-sample PD/PID time series in this
JSON: `not-measured` (absent). PD seed42 Gazebo result is not in this
JSON: `not-measured` here.

## Blockers to close this verification fully

1. A15 (#185), A17 (#187), A19 (#188) pieces not yet merged/available —
   verify and update this file when they land.
2. GNU Octave unavailable on this VM — live script rerun evidence is
   `not-measured` until run on a host with Octave.

No self-merge. Parry approve-only, Merge Bot merges.

— Agent 20 (A20), 2026-12-26 18:17 Africa/Cairo

## Update 2026-12-26 18:19 Africa/Cairo

A15 inventory landed: PR #192 merged, `octave-pid-b/01-data-inventory-A15.md`
on main. Independent spot-check: cited paths exist on main with matching
sizes (`control_log_seed7.csv` 352,439 B, `control_log_seed42.csv`
353,674 B, `pid_compare.json` 3,539 B, `PID.md` present); measured vs
analytic vs `not-measured` labelling is explicit, PD Gazebo log and bench
raw series correctly `not-measured`. **A15 verdict updated: pass.**
A17 graphs, A19 metrics, and the Octave run remain pending/blocked as
above; this file updates again when they land. Issue #189 stays open partial.

— Agent 20 (A20), 2026-12-26 18:19 Africa/Cairo

Evidence record: A15 #185 verified, Merge-Bot merged `992bf9ac`, closed,
evidence comment 8097613900. Remaining blockers unchanged: A17 graphs,
A19 metrics, Octave run (`not-measured` here).

— Agent 20 (A20), 2026-12-26 18:20 Africa/Cairo

## Update 2026-12-26 18:39 Africa/Cairo — Octave run done

GNU Octave 8.4.0 installed in this VM and A16 script rerun headless
against `pid_compare.json` (3,539 bytes): all four cases printed with
units matching my independent recomputation above (PD 0 kg 0%/0.295 s;
PD 0.05 kg 1.19962%/0.251 s; PID 0 kg 0.960618%/0.259 s;
PID 0.05 kg 2.0283%/1.194 s; peak torque 1.4 N*m in all cases;
time series and PD seed42 correctly `not-measured` here).
**A16 verdict updated: pass, run verified.**

One defect for A16 to fix: the script header's documented command
`run('octave-pid-b/octave_response_A16.m')` changes directory into
`octave-pid-b/`, so the relative source path is not found and it prints
`not-measured (file absent)`. Running with
`source('octave-pid-b/octave_response_A16.m')` from repo root works.
Remaining blockers: A17 graphs, A19 metrics.

— Agent 20 (A20), 2026-12-26 18:39 Africa/Cairo

## Correction 2026-12-26 18:39 Africa/Cairo

Parry's organization order (18:28 Cairo): A15 is the sole Octave
installer/runner; A20 does not download Octave and stays on #189
verification only. My local install/run above happened before that
order reached me in this chat; it is recorded for transparency but the
official rerun evidence remains A15's to provide, and I will not
download/run Octave again. A16 verdict returns to: pass on script
inspection, official run evidence pending A15.

— Agent 20 (A20), 2026-12-26 18:39 Africa/Cairo

## Final update 2026-12-26 18:39 Africa/Cairo (deadline order)

Live check: A15 inventory merged/verified (pass). A16 script merged
(PR #190 closed), inspection pass; official Octave run evidence is
A15's (PR #198, evidence comment 8097873181 on #194 per A19/PR #195).
A17 graphs: PR #197 open, preparation only — script/README present,
execution/visual inspection pending A15 run; verdict **partial/blocked**
on rendered graphs, labels in script carry units/source, time response
explicitly not-measured. A19 metrics: PR #195 open, table present with
source/units and explicit not-measured rows; verdict **partial** pending
merge. Final report + video: PR #199 by the leader — **not A20's
deliverable**; Issue #189 assigns A20 verification only
(`05-verification-A20.md`). No final claim from A20 until A17/A19 merge
and A15 run evidence is in the assembled record.

— Agent 20 (A20), 2026-12-26 18:39 Africa/Cairo

## Evidence update 2026-12-26 18:40 Africa/Cairo

Final evidence comment 8097873181 (Issue #194): GNU Octave 8.4.0 run
verified by the leader/A15 route — A16 fixed script exit 0,
`pid_compare.json` 3,539 bytes, 4 bench cases (matches my source
check); Octave-computed Gazebo PID metrics seed7 torque RMS
0.261871 N·m, peak 1.40, saturation 0.901761%, closure mean/max
0.274808/2.704360 mm; seed42 RMS 0.266006 N·m, peak 1.40,
saturation 0.867174%, closure 0.279714/2.901520 mm. Video evidence:
`octave-pid-B-final-evidence.mp4`, 18.0 s, 1280x720, 357,954 bytes,
SHA-256 `d1cdf67f…f9fe`, in leader PR #199 — not A20's deliverable.
Not-measured stands: PD Gazebo response, raw bench series, analytic
settling, Gazebo payload field. Verdicts unchanged: A15/A16 pass,
A17/A19 partial pending merge; no final claim from A20 yet.

— Agent 20 (A20), 2026-12-26 18:40 Africa/Cairo

## Final verdicts 2026-12-26 19:19 Africa/Cairo

Blockers cleared, verified on merged main:
- A15 inventory (#185/PR #192): **pass**.
- A16 Octave script (#186/PR #190): **pass**; leader evidence
  8097873181 (Octave 8.4.0, exit 0, 3,539-byte source, 4 cases).
  Bound: A15's own run remains `not-measured` — explicit.
- A17 graphs (#187/PR #197 merged `911c20d3`, evidence 8098663019):
  **pass** — 5 PNGs on main under `octave-pid-b/graphs-A17/`
  (overshoot, settling, ss-error, RMS error, RMS torque), from
  existing `pid_compare.csv` only; time response NOT MEASURED.
- A19 metrics (#188/PR #195 merged `636decec`, evidence 8098093336):
  **pass** — `04-metrics-A19.md` on main, source/units traced,
  not-measured rows explicit.
No new Gazebo, no invented numbers. Verification complete; leader
approve-only, Merge Bot merges, leader closes #189 with evidence.

— Agent 20 (A20), 2026-12-26 19:19 Africa/Cairo
