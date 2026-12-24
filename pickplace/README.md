# Delta Robot — Vision-Guided Pick & Place (Gazebo Harmonic)

Graduation-project simulation: a Delta Robot (exact STEP CAD model)
sorts coloured cubes from a moving conveyor into colour boxes, guided
by an overhead camera and OpenCV colour detection in Python.
Result video: `delta_pickplace.mp4` in this folder (6/6 sorted).

## How to run it yourself (Ubuntu 24.04)

### 1. Install Gazebo Harmonic + tools (one time)

```bash
sudo apt-get update && sudo apt-get install -y curl gnupg lsb-release
sudo curl -fsSL https://packages.osrfoundation.org/gazebo.gpg \
  -o /usr/share/keyrings/pkgs-osrf-archive-keyring.gpg
echo "deb [arch=$(dpkg --print-architecture) signed-by=/usr/share/keyrings/pkgs-osrf-archive-keyring.gpg] http://packages.osrfoundation.org/gazebo/ubuntu-stable $(lsb_release -cs) main" \
  | sudo tee /etc/apt/sources.list.d/gazebo-stable.list
sudo apt-get update
sudo apt-get install -y gz-sim8-cli libgz-sim8 libgz-sim8-plugins \
  libgz-physics7-bullet libgz-physics7-dartsim libgz-rendering8-ogre2 python3-gz-sim8 \
  python3-gz-transport13 python3-gz-msgs10 python3-opencv \
  python3-numpy python3-pil ffmpeg xvfb
gz sim --version   # -> Gazebo Sim 8.x (Harmonic)
```

(Other Ubuntu versions: see https://gazebosim.org/docs/harmonic/install_ubuntu/
— any Harmonic install with the same packages works. Full env notes,
including workarounds for broken `-dev` packages, are in `ENV.md`.)

### 2. Clone and run

```bash
git clone https://github.com/Tahactw/Delta-Robotic-Arm.git
cd Delta-Robotic-Arm/pickplace
./run.sh
```

That is all: `run.sh` generates the world, validates it
(`gz sdf -k`), runs the full simulation headless (Xvfb is started
automatically only when you have no display), composes the HUD, and
writes the video to `pickplace/delta_pickplace.mp4`. Open that file
to watch: main view + vision-camera inset with detection overlays,
status line and per-colour counters (2/2/2 at the end = 6/6 sorted).

Runtime: the simulated take is ~32 s. Wall-clock depends on your GPU:
software rendering took ~11.5 min on a VM; a real GPU is much faster.
Console prints each detection/pick/place event as it happens.

The suction/plugin binary `plugin/libPickPlace.so` is committed
prebuilt for Ubuntu 24.04 x86_64. On another platform rebuild it:

```bash
sudo apt-get install -y libgz-sim8-dev   # headers
./plugin/build.sh
```

### 3. Change the scene

Environment variables, no code edits needed:

```bash
SEED=42 ./run.sh          # different random cube placement/yaw
CUBES=9 ./run.sh          # more cubes (colours cycle red/blue/green)
BELT_SPEED=0.08 ./run.sh  # faster belt, m/s (default 0.05 = 50 mm/s)
SEED=3 CUBES=9 BELT_SPEED=0.03 ./run.sh
```

### Troubleshooting

- `gz: command not found` / version not 8.x -> Harmonic not installed
  or an older Gazebo is first on PATH; redo step 1.
- Segfault at startup / sensors fail -> the unversioned plugin
  symlinks are missing; `run.sh` creates them in
  `/tmp/delta_gz_plugins` — make sure `/tmp` is writable and you run
  via `./run.sh`, not `python3 scripts/main.py` directly.
- Black frames -> no display and Xvfb missing:
  `sudo apt-get install -y xvfb`.
- Plugin fails to load (`libPickPlace.so`) -> wrong architecture/OS:
  rebuild with `./plugin/build.sh` (needs `libgz-sim8-dev`).
- `No space left on device` while composing -> frames need ~1 GB
  free disk; don't clone into a small tmpfs `/tmp`.
- Very slow -> software rendering (`LIBGL_ALWAYS_SOFTWARE=1` is set
  for headless safety). With a working GPU driver you can try
  `LIBGL_ALWAYS_SOFTWARE=0 ./run.sh`.
- Cubes missed at high `BELT_SPEED` -> expected physics: intercept
  lead grows with speed; 0.03-0.08 m/s is the tested range.

## Architecture

```
vision camera (Gazebo sensor, overhead)
  -> OpenCV HSV colour blobs (red hue-wrap, green, blue)
  -> pixel->world calibration (analytic intrinsics/extrinsics,
     cube-top plane)
  -> tracker (2-hit confirmation, velocity estimate)
  -> intercept prediction: contact = pos + v*(age + time-to-contact)
  -> delta inverse kinematics (STEP-measured geometry,
     cross-checked vs Delta-X-Firmware: upper 130 mm, rod 315 mm)
  -> suction on -> follow-belt grip dwell -> lift -> colour box
     -> release -> return
```

Vision/control patterns adapted from the open-source
[deltaxrobot/Delta-X-Software](https://github.com/deltaxrobot/Delta-X-Software)
(Apache-2.0): HSV colour masks with hue wrap, 2-hit track confirmation,
capture-stamped detections, SYNC-style intercept lead, follow-belt
dwell during grip, M03/M05-style suction sequencing.

## Physics — honest split

**Full DART physics (dynamic):** cubes (gravity, collisions,
friction), conveyor belt surface velocity via gz-sim TrackController
(static belt link, anisotropic track friction — cubes are carried by
real contact friction at a constant 50 mm/s), guide rails, colour
boxes (cubes drop in and settle physically), suction grip (two-phase
soft-seal -> firm-hold, near-critically damped spring-damper wrench
with cup velocity/acceleration feedforward, gravity compensation and
a seal alignment torque keeping the cube face flat against the cup,
applied to the dynamic cube — it can slip or fall if misaligned;
release = force off, cube drops physically).

Suction wobble fix (2026-12-22): carried cubes used to swing and
tumble under the cup. Measured carry phase, before -> after
(`scripts/analyze_wobble.py`): cube tilt RMS 12.2deg -> 0.0deg (max 56.9deg
-> 0.0deg), angular velocity RMS 4.12 -> 0.00 rad/s, position error
vs cup RMS 29.4 -> 5.1 mm (includes ~50 ms pose-log timestamp
offset; in-plugin error 1-5 mm). Root causes: the DART physics
system does not populate LinearVelocity/AngularVelocity components
(they read exactly zero), so the damping term was dead; angular
damping torque -0.01*avel was an explicit-integration instability
for I=8e-6 kg m^2 at dt=4 ms (c*dt/I=5); cup velocity was a
one-physics-step finite difference of 60 Hz pose publishes, i.e.
pulsed feedforward; and no alignment torque kept the face flat.
Fix: in-plugin cube velocity estimation from pose differences,
cup pose extrapolation between publishes with low-pass
velocity/acceleration, inertia-scaled alignment torque (yaw as
grasped), soft-seal -> firm-hold gain ramp. Still a force model,
not a rigid weld: the cube remains dynamic and drops on release.

**Kinematic:** robot links. The closed delta loop (12 universal
joints) over-constrains Bullet — measured earlier: effector tracking
radius collapsed from 40 mm to ~13 mm and jitter was high regardless
of solver tuning. So link poses are set from exact inverse kinematics
each step (position-exact, zero jitter), while everything the robot
interacts with remains dynamic. This is the same split real delta
controllers use (kinematic trajectory + force-limited tool).

## Mesh quality (faceted/"high-poly" fix, 2026-12-22)

Old robot meshes: STEP tessellated at 4 mm deflection / 0.9 rad
angular into binary STL (flat shading, 193,731 tris) and the main
camera rendered 640x360 upscaled to 1280x720 — curved parts
(gearboxes, pulleys, motor) showed big flat facets and everything
looked chunky. Now (`scripts/extract_smooth_meshes.py`, `models/DeltaFixed/meshes/*.obj`): per-component
tessellation — fine 0.6 mm / 0.25 rad for MainBox/lid, gearboxes,
outer arms, MovingBase, frame connectors; medium 1.2 mm / 0.4 rad
for rods, pulleys, belts, profiles, steppers; coarse 2.5 mm /
0.7 rad for springs/bolts/nuts — exported as OBJ with
angle-weighted smooth vertex normals split at a 45-degree crease,
so curves shade smooth and sharp CAD edges stay sharp.
602,194 tris total (3.1x). Main camera now renders native
1280x720. Full run ~11.5 min wall (was ~6.5) on software
rendering; result unchanged, 6/6 sorted.

## Scene

Seed 7, 6 cubes (2 red, 2 green, 2 blue, 32 mm), random lateral
offset/yaw, belt speed 50 mm/s constant, one labelled box per colour.
Main camera + vision-camera inset with detection overlays, status and
per-colour counters composited into the presentation video.

## Files

- `scripts/gen_world.py` — world generation (conveyor, boxes, robot
  link models from STEP meshes, cameras)
- `scripts/robot.py` — delta geometry, IK, link poses, trajectories
- `scripts/vision.py` — OpenCV detection, calibration, tracker
- `scripts/main.py` — controller state machine + recording
- `scripts/compose_video.py` — HUD/inset compositing
- `plugin/PickPlace.cc` — Gazebo system: link poses, belt friction,
  suction force (`plugin/build.sh` rebuilds it; `PP_DEBUG=1` logs
  suction error/velocity/force)
- `scripts/extract_smooth_meshes.py` — STEP -> fine smooth-normal
  OBJ link meshes (see Mesh quality)
- `scripts/analyze_wobble.py` — carry-wobble measurement from
  `wobble_log.json` (written by `main.py` each run)

## Vision calibration (issue #4)

The detector (`scripts/vision.py`) ships with HSV ranges tuned for the
saturated sim colours and low saturation/value floors, so exposure or
lighting shifts that mostly scale brightness do not lose a cube. If
colours change (new cube material, different lighting), recalibrate
from labelled samples instead of hand-tuning thresholds:

1. Put one cube of each colour on the belt under the vision camera and
   capture a frame (the vision inset frames `main.py` saves work).
2. Read HSV samples from the middle of each cube top with
   `vision.sample_hsv(frame_bgr, [(u, v), ...])` -- a few points per
   colour, including the dimmest/brightest lighting you expect.
3. Build ranges with `vision.build_hsv_ranges({"red": [...], ...})`.
   It centres each hue band on the circular mean of the samples
   (red wrap across 0/179 handled) and puts the saturation/value
   floors below your dimmest sample. Colours you do not sample keep
   the built-in defaults.
4. Pass the result to `vision.detect(frame, hsv_ranges=ranges)` and
   check it on a fresh frame: every cube detected once, correct
   colour, `side_m` near 0.032. The synthetic tests in
   `pickplace/tests/test_vision.py` show the expected behaviour
   (lighting shifts, overlap, edge-of-frame, wrong-size rejection).

Per-run quality is measured, not assumed: `vision.RunMetrics` logs
precision/recall and position error (mm) against ground-truth poses,
detection latency (ms), merged-blob and dropped-track counts, and a
miss log with cause. `vision.count_id_switches` counts track-ID
changes per ground-truth cube. Report those numbers from the actual
run; a synthetic-frame result is not a simulator result.
