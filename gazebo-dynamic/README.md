# Delta Robot — Gazebo Dynamic Pick & Place

Vision-guided colour sorting in Gazebo Harmonic (gz-sim 8), built by
continuing the good parts of the earlier Gazebo work (overhead-camera
OpenCV detection, conveyor contact friction, dynamic cubes/boxes,
suction as a force on a dynamic cube, HUD video) and fixing its weak
parts. Second pass after review: bins were overlapping each other
(0.15 m wide on 0.09 m centres) and sat outside the comfortable
workspace (joint-limit saturation), cubes dropped ~0.22 m and stacked
on each other, the frame posts were disconnected and the cup
penetrated the cube top. Bins are now non-overlapping on a raised
sorting table inside the workspace with two offset slots per colour,
place height keeps the cup clear of the bin walls, trajectories are
gentler (≤0.45 m/s) with velocity-feedforward PD + gravity
feedforward, and the frame is a connected rectangular profile frame.

| Earlier weakness | Fix here |
|---|---|
| Robot links kinematic (exact IK poses, no motor torque/inertia) | Real revolute motor joints driven by torque-limited PD in a custom C++ plugin; hard limit 1.40 N·m at the output shaft (0.52 N·m holding × 3:1 × η 0.90), backlash deadband 0.004 rad, joint damping/friction, link masses/inertias (aluminium upper arms + forearm tubes, PLA brackets/platform) |
| Closed loop not simulated | gz-physics (DART/Bullet) drops loop-closing joints, so the six platform ball joints are enforced in the plugin as stiff spring-damper constraint wrenches; closure error is logged every 10 ms (mean ≈0.28 mm, max ≈2.9 mm across seeds 7/42) |
| Belt 50 mm/s, ~4.7 s/cube | Belt 100 mm/s, ~4.2 s/cube including approach from upstream camera |
| Geometry rounded (75/35/315 mm) | STEP-measured: Rb 74.65 mm, Rp 34.7 mm, L1 129.9 mm, L2 315.7 mm, rod-pair spacing 56.7 mm |
| Success counted, not verified | Final cube poses scored against box bounds (`verified` in `results/run_result.json`); torque/closure/suction-error logged in `results/control_log.csv` |
| One seed | Validated on seeds 7 and 42 (random lateral offset/yaw): **6/6 verified in both**, torque saturation ≈1% of samples |

## Honest limits
- Suction is a capped spring-damper wrench (8 N cap, engages only if
  the cube is within 28 mm of the cup target), not airflow simulation.
- Loop closure is a penalty constraint, not a hard joint (see above);
  its error is measured, not hidden.
- Robot visuals are clean primitives in the real colours (yellow
  printed parts, black brackets/profile, white aluminium arms), not
  the STEP meshes — dynamics use the real masses/geometry.
- Cube mass 50 g; motor torque peaks hit the 1.40 N·m cap briefly
  during fast carries (saturation fraction logged).

## Run (Ubuntu 24.04)
Install Gazebo Harmonic (see gazebosim.org/docs/harmonic/install_ubuntu)
plus `python3-gz-sim8 python3-gz-transport13 python3-gz-msgs10
python3-opencv xvfb ffmpeg`, build the plugin
(`libgz-sim8-dev` then `./plugin/build.sh`), then:

```bash
./run.sh                 # seed 7, 6 cubes, belt 100 mm/s
SEED=42 ./run.sh         # different random placement
BELT=0.08 ./run.sh       # belt speed m/s
```

Outputs: `results/delta_gazebo.mp4` (1280×720, HUD + vision inset),
`results/run_result.json`, `results/control_log.csv`.

## Visuals / HUD / assets (issue #8, Agent 5)
White-studio scene, real-colour visual detail, pick/place close-up
inset, and HUD with live torque vs 1.40 N·m + closure error.
See `VISUALS.md`; regenerate presentation assets with
`python3 scripts/make_assets.py` after a run.

## Vision module (issue #4)

`scripts/vision.py` is the detection/tracking layer `main.py` uses:
HSV colour blobs (the exact ranges verified on seeds 7/42) plus a
shape/size gate (equivalent side, aspect, extent, solidity; merged
same-colour blobs flagged, edge-of-frame blobs kept as `partial`),
a persistent-ID `Tracker` (constant-velocity prediction, global
assignment, occlusion coasting, least-squares velocity with no
belt-direction clamp), and measured metrics (`evaluate_detections`,
`count_id_switches`, `RunMetrics` — latency/track stats land in
`results/run_result.json` under `vision`; precision/recall are
`null`, not 1.0, when no ground truth was scored). The tracker
updates on every vision frame including during pick moves, merged
blobs are judged against the position-dependent top+side blob area
(not the top alone), and `select_target` picks a confirmed track
predicted into the window or falls back to the raw detection, so
selection is never stricter than the base detector it replaced. Calibration: overhead
camera (-0.55, 0, 1.05), 640x480, hfov 1.15, 40 mm cubes, cube-top
z=0.22 — identical mapping to the inline detector it replaced.
Headless synthetic tests: `python3 -m unittest discover -s
gazebo-dynamic/tests -v` (numpy + opencv). Synthetic seeds do not
replace Gazebo seed runs.

## Throughput / payload scenarios (issue #6)

`scripts/scenario.py` parameterises the stream (cube count, belt
speed, arrival gap, 4th colour, cube mass/size, controller speed)
with defaults exactly preserving the validated seed-7/42 scene.
See [`THROUGHPUT.md`](THROUGHPUT.md) for the analytic matrix and
measured-sweep commands (`scripts/sweep.py --analytic` /
`--gazebo`).  Note: the former analytic point (150 mm/s, 200 g,
gap 4.6 s, 4 colours) FAILED Dash's measured gate 2026-12-24
(verified 1/20, measured cycle 7.57 s/cube vs the 4.28 s
move-phase estimate) and is withdrawn.  Verified operating
point (measured 12/12, Dash gate 2026-12-25): 100 mm/s, 50 g,
gap 11.0 s, 12 cubes, 3 colours (the 20-cube / gap 9.0 s point verified only 16/20
measured, cycle 8.73 s/cube, and is withdrawn):

```bash
CUBES=12 N_COLORS=3 CUBE_MASS_G=50 ARRIVAL_GAP_S=11.0 BELT=0.10 ./run.sh
```

Measured history (2026-12-25): the former 20-cube point first
crashed at the last cube (uncapped layer-3 carry z=0.48 is
IK-unreachable; heights now capped/validated), then completed at
16/20 verified — stacking past layer 1 exceeds motor joint
limits.  Carry height no longer rises with the stack and stacked
moves run slower; the lowered 12-cube point above then
measured 12/12 verified at Dash's 2026-12-25 gate (cycle
10.36 s/cube, saturation 0.79%; see THROUGHPUT.md).

## Vision realism (#55)

`--vision-realism` (or `VISION_REALISM=1`) applies deterministic
camera degradation to vision frames before detection: exposure/gamma,
vignetting, optical blur and seeded sensor noise
(`vision.apply_camera_realism`). Off by default, so validated seed
7/42 runs are unchanged; enable it to measure detection robustness
under realistic imaging, and check `vision_realism` in
`results/run_result.json` to see which mode a run used.
