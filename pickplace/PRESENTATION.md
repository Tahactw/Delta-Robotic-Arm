# Delta Robot — Vision-Guided Pick & Place Sorting

## Problem
Sort randomly placed coloured cubes from a moving conveyor into
colour-matched boxes with a Delta Robot (parallel robot), using only a
camera for part localisation.

## System architecture
1. **Robot** — Delta Robot model built from the original STEP CAD
   assembly (195 parts). Geometry measured from CAD and cross-checked
   against the open-source Delta-X-Firmware (upper arm 130 mm,
   forearm rod 315 mm, base radius 75 mm, effector radius 35 mm).
2. **Vision** — overhead Gazebo camera looking at the belt; Python +
   OpenCV HSV colour segmentation (hue-wrap for red), contour
   centroid, analytic pixel→world calibration on the cube-top plane.
   Detection runs on rendered camera frames only.
3. **Tracking & intercept** — multi-object tracker with 2-hit
   confirmation and regression velocity estimate; contact point
   predicted as `pos + v·(frame age + time to contact)`, with a
   follow-the-belt dwell during grip (patterns adapted from the
   open-source Delta-X-Software, Apache-2.0).
4. **Kinematics** — closed-form delta inverse kinematics driving
   smoothstep trajectories; effector follows the moving cube,
   descends, suction on, lifts, moves to the colour box, releases.
5. **Physics** — Gazebo Harmonic + DART: cubes, belt contact
   friction (TrackController surface velocity, constant 50 mm/s),
   guide rails, boxes and suction force are fully dynamic; robot
   links are kinematic (exact IK) because the closed delta loop
   over-constrains rigid-body solvers — measured tracking collapse
   in earlier experiments.

## Results (seed 7, one continuous take)
- 6 cubes (2 red, 2 green, 2 blue), random lateral offset and yaw
- **6/6 picked and sorted into the correct colour box**
- Belt speed 50 mm/s constant; pick cycle ≈ 4.7 s per cube
- Vision detection error ≈ 5–10 mm against ground truth (scoring
  only; control uses camera data exclusively)
- Video: 1280×720, 30 fps, 32.4 s, with vision-camera inset,
  detection overlays, status line and per-colour counters
- Suction hold stability (measured during carry): cube tilt RMS
  0.0° and position error vs cup ≈5 mm after a suction-model fix
  (two-phase soft-seal/firm-hold damped force + seal alignment
  torque); before the fix cubes swung ±30 mm and tumbled up to
  57° mean max tilt under the cup

## Limitations / next steps
- Robot link dynamics (motor torque, link inertia) not simulated;
  suction is a capped force model, not airflow simulation.
- Next: joint-space dynamics with DART loop closure, vacuum
  pressure sensing with grip confirmation, encoder-stamped
  detections as in Delta-X-Software, hardware-in-the-loop test.

- Visual quality: robot meshes re-tessellated from the STEP
  (fine 0.6 mm / 0.25 rad on body/arms, smooth normals with
  45-degree crease, 602k tris vs 194k flat-shaded STL before)
  and main camera at native 1280x720 (was 640x360 upscaled).
