# Throughput & payload expansion — gazebo-dynamic (issue #6)

Adapted to the canonical dynamic base after the #3 integration
landed (main `9589105`); the earlier `pickplace/` version of this
work is superseded and its enabling patches are dropped from PR #10
(including the `vision.py` tracker-clamp hunk, superseded by
Agent 1's PR #9).  Root README already carries the canonical-base
note from the integration merge, so it is untouched here.

## What was hardcoded in the dynamic base (verified in code)

| Parameter | Where | Value |
|---|---|---|
| Colours | `gen_world.py` cube/boxbin, `main.py` HSV/BOX/counts | 3 (red/green/blue) |
| Cube size / mass / inertia | `gen_world.py` `cube()` | 40 mm / 50 g / 1.3e-5 |
| Suction gravity comp / cap / target | `plugin/DeltaControl.cc` | 0.05 kg / 8 N / cup−20 mm |
| Spawn stream | `gen_world.py` `world()` | x = −0.65 − 0.46·i, belt 3.6 m |
| Bins | `gen_world.py`, `main.py` BOX | 105 mm at x = −0.115/0/+0.115, y = −0.165 |
| Place slots | `main.py` SLOTS | 2 per colour, then stacking at same height |
| Belt / cubes / seed | `run.sh`, `main.py` args | 100 mm/s / 6 / 7 (already parameterised) |
| Sim budget | `main.py --max-sim` | 70 s |
| Scoring | `main.py` final-pose check | \|dx\|,\|dy\| < 0.047, 0.21 < z < 0.34 |

## What this change does

`scripts/scenario.py` is the single source of truth (env-driven;
see its docstring).  `gen_world.py`, `main.py` and the plugin read
it with **defaults exactly preserving the validated scene**:
seed 7/42, 6 cubes, 100 mm/s, 50 g, 40 mm, 3 colours.  Verified:
the generated world SDF for the default scenario is **byte-identical**
to the pre-#6 generator for both seed 7 and seed 42, and the new
scorer reproduces the committed seed-7 result as 6/6 verified.
Plugin suction overrides are emitted into the SDF only for
non-default mass/size, so the default world does not change at all.

Expansion knobs: `CUBES`, `BELT_SPEED`, `ARRIVAL_GAP_S`
(spacing = belt × gap, jittered), `N_COLORS=4` (+yellow, HSV range
disjoint from red/green, only enabled in 4-colour runs),
`CUBE_MASS_G` (10–500), `CUBE_SIZE_MM` (20–50), `MIXED_SIZES`,
`SPEED_SCALE` (controller move speeds).  The belt lengthens upstream
only (downstream pick zone fixed), place slots stack in layers with
raised place height, descend height and suction target scale with
cube edge, and the sim budget scales with stream length.

4-colour bins are 90 mm on a 95 mm pitch (centres ±0.1425/±0.0475),
not 105 mm on the legacy pitch: at x = ±0.1725 the place point
needs q = 91° at place height, past the 83° (1.45 rad) motor limit;
at 95 mm pitch the worst place angle is 81.8°.  `scenario.py`
checks every bin place point against IK + joint limits (stdlib IK
mirror cross-checked against `kinematics.py`, max diff 2e-16 rad).

## Measured gate FAILED — former recommended point withdrawn

Dash ran the measured gate 2026-12-24 (seed gates PASS: seeds 7+42
both 6/6 sorted/verified; tests 59/59).  The measured sweep
`--gazebo --quick` at the former analytic recommended point
(**150 mm/s, 200 g, gap 4.6 s, 20 cubes, 4 colours, seed 7**)
**FAILED: verified 1/20, sorted 4/20, dropped 19, vision tracks
16/20, measured cycle 7.57 s/cube.**  That point and its
13.0 cubes/min claim are withdrawn; do not use them.

Diagnosis: the analytic cycle (4.28 s) was only the sum of
`main.py` move phases + dwell.  It omitted vision
search/confirmation, intercept tracking, dynamics settling,
stacking places and failed-pick recovery, underestimating the
effective service cycle by ~77% (7.57 s measured).  With arrival
gap 4.6 s < 7.57 s the queue backs up without bound; at 150 mm/s
the 0.35 m pick window is only 2.33 s, so backed-up cubes pass
unpicked (dropped 19), and vision tracking itself degraded to
16/20 at that belt speed, compounding 200 g + 4 colours.  Belt
speed, mass and colours were all raised at once, so no single
factor is isolated by that run.

## Corrected model + verified operating point

`scenario.py` anchors feasibility to the **measured effective
cycle 8.73 s** (`MEASURED_CYCLE_S`, Dash re-gate 2026-12-25 in the
stacked regime; 7.57 s was the earlier failed-stream cycle);
4.28 s remains only as the move-phase floor (`MOVE_CYCLE_S`).
Feasibility uses the jittered minimum gap (gap x 0.85 at 15%
spacing jitter).  `results/analytic_matrix.csv` regenerated:
48 points, belt 100/150/200 mm/s x mass 50/200/350/500 g x
arrival gap 4.6/7.57/9.0/11.0 s, 12 cubes, 3 colours — 12/48
feasible (only gap 11.0 s); both measured-failed gaps are
infeasible at every belt speed/mass.  Analytic throughput ceiling
is 60/8.73 = 6.9 cubes/min before any margin.

Verified operating point (**MEASURED-VERIFIED 12/12 by Dash's
gate 2026-12-25**, PR #10 merged 2691c363, cycle 10.36 s/cube,
saturation 0.79%, seeds 7+42 6/6): **100 mm/s belt, 50 g,
arrival gap 11.0 s, 12 cubes, 3 colours**
(`sweep.py --gazebo --quick`).  Rationale: validated
belt/mass/colour set; 12 cubes = 4/colour = layer 1 max (layer
>= 2 place points exceed motor joint limits, see below);
jittered minimum gap 9.35 s exceeds the measured 8.73 s cycle
(5.5 cubes/min ceiling).  Only after that passes should one
factor at a time step up, each measured.

## Measured sweep — Dash to re-run (needs Gazebo)

No Gazebo in Agent 3's VM (`gz` absent), so **no new measured
numbers are claimed here**.  On a Gazebo machine, after
`./plugin/build.sh`:

```bash
SEED=7 ./run.sh && SEED=42 ./run.sh        # must stay 6/6 verified
python3 scripts/sweep.py --gazebo --quick  # verified operating point
python3 scripts/sweep.py --gazebo          # 100/150/200 x 50..500 g, gap 11.0
```

Preflight (#57): gazebo points that `scenario.analytic_point`
calls infeasible, or that stack past 4 cubes/colour (layer >= 2,
joint-limit bound), are recorded as
`skipped_infeasible_preflight` without launching Gazebo;
`--force` overrides for deliberate boundary probes.  Each point
scores verified success from final cube poses
(`scripts/score_run.py`, never controller counters) plus torque
saturation % and closure error from `results/control_log.csv`, and
checkpoints its CSV row immediately.

## Checks run for this change

- `python3 -m unittest discover -s gazebo-dynamic/tests` — 16/16 pass
  (stdlib only).
- Default world SDF byte-identical to pre-#6 generator, seeds 7+42.
- Scorer on committed `results/run_result_seed7.json` — 6/6 verified.
- Expansion world generation (valid XML, yellow bin, suction
  overrides) was checked pre-repair; `gz sdf -k` needs Gazebo.
- Plugin change is small and default-preserving but **not compiled**
  here (no gz headers in this VM); `./plugin/build.sh` is part of
  the measured-sweep run above.

## Re-gate crash 2026-12-25 — layer-3 stacking height (fixed, unmeasured)

Dash re-gated head `26b25d3`: tests 61/61, seeds 7+42 PASS 6/6
(33.60 s), but measured `sweep --gazebo --quick` at the corrected
point (100 mm/s, 50 g, gap 9.0 s, 20 cubes, 3 colours) crashed
twice deterministically: SIGABRT at sim t=171.894 s, no
`run_result.json`. The corrected point is therefore still
UNMEASURED.

Diagnosis (code + stream arithmetic; Dash's logs not accessible to
Agent 3, no Gazebo in Agent 3's VM): cube 19, the last cube, is the
7th green. Two slots/layer stacking put its carry point at layer 3,
z=0.36+3x0.04=0.48 over the green slot (-0.018,-0.170) — the only
IK-unreachable commanded point in the whole 20-cube/3-colour stream
(`scenario.ik_angles` is None there; z=0.47 is the last finite
height). `kinematics.ik` raises ValueError, `send_q` did not catch
it, and the interpreter exit tripped the known gz Server destructor
abort — hence SIGABRT and no result file (written only at the end).
Timing fits: cube 19 enters the pick window at t~=169.0 s
(spawn x=-17.088 m at 100 mm/s), pick moves take ~1.7 s, and the
carry interpolation crosses the reach boundary at t~=171.9 s.
`scenario.validate()` only checked box centres at carry height,
never slot offsets or stacked layers.

Fix: carry/place heights capped (`CARRY_Z_MAX=0.44`,
`PLACE_Z_MAX=0.42`, IK-finite at every box/slot, 3 and 4 colours;
layer-3 place is a gentle set-down, centre target 4 mm below
resting centre); `validate()` now checks every slot point the
stream commands and rejects over-capacity streams up front;
intercept x clamped to the reachable descend range; `main.py`
always writes `run_result.json` (partial, with `error`) and exits
nonzero instead of aborting; scorer verified-z bound extends to
the top layer actually placed (layer-3 resting centre 0.366 m was
above the legacy 0.34 m bound). Validated counts 0/1 slot points
are byte-unchanged, so seed 7/42 behaviour cannot change. Stacked
layers >=1 still command q past Q_MIN (pre-existing; joint
saturates at its limit) — whether stacked places verify is for
Dash's measured re-gate to show.

## Re-gate 2026-12-25 — 16/20 at 20 cubes (claim lowered)

Dash re-gated head `1c64af6`: tests 120/120, seeds 7+42 PASS 6/6
(saturation ~1.4%, closure ~0.35 mm).  Sweep `--quick` at
100 mm/s, 50 g, gap 9.0 s, 20 cubes, 3 colours completed without
crashing (174.65 s, past the old crash point) but verified only
**16/20** (dropped 3, missed_pick 1, cycle 8.73 s/cube,
saturation 10.41%, closure 2.84 mm).  The 20-cube / gap 9.0 s
claim is withdrawn.

Diagnosis (code + joint-limit arithmetic; no Gazebo in Agent 3's
VM): (1) layer >= 2 place points (z >= 0.40 m) command q
0.3-0.8 rad past Q_MIN at every slot — the platform physically
cannot reach them, so stacked places saturate and drop;
(2) layer-1 carry z=0.40 m likewise exceeded Q_MIN by
0.12-0.36 rad, although the held cube bottom at carry z=0.36 m
(~0.278 m) already clears the layer-0 stack top (0.266 m) — the
carry raise was unnecessary saturation; (3) gap 9.0 s with 15%
jitter gives effective gaps down to 7.65 s, below the measured
8.73 s cycle — the missed pick.

Fix: carry height no longer rises with the stack
(`CARRY_Z_MAX = PLACE_Z`); stacked carry/place moves run slower
(vmax 0.30/0.12 vs 0.40/0.18, counts 0/1 unchanged so seed
behaviour cannot change); claimed point lowered to 12 cubes
(4/colour, layer 1 max) at gap 11.0 s (above);
`MEASURED_CYCLE_S` updated to 8.73 s and feasibility is
jitter-aware; `sweep.py --quick` now actually uses the REGATE
cube count (it previously fell back to the `--cubes` default).
The new point is UNMEASURED until Dash re-gates it.

## Close-out 2026-12-25 + sweep preflight (#57)

Dash re-gated Repair 3 head `e3aa7c8`: tests 122/122, seeds
7+42 6/6, measured `--quick` at the lowered point (100 mm/s,
50 g, gap 11.0 s, 12 cubes, 3 colours) = **12/12 verified**,
cycle 10.36 s/cube, saturation 0.79%. PR #10 merged
(`2691c363`). The "UNMEASURED" notes in the repair sections
above are historical and superseded by this result.

#57 adds sweep preflight: analytically infeasible or
over-stacked (>4/colour) gazebo points are skipped and recorded
before Gazebo launches (`--force` overrides), so a withdrawn
point cannot silently burn a measured run again.
