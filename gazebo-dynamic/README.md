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
