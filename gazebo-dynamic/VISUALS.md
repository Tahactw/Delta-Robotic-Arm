# Visuals, studio scene, HUD and presentation assets (issue #8)

Owner: Agent 5, Squad 1, under Dash. Base: `main` @ 9589105
(dynamic Gazebo base landed by Dash, issue #3).

## What changed (visuals only — dynamics unchanged)
- `scripts/gen_world.py`: white-studio backdrop (visual-only walls, no
  collision, clear of the workspace), softer sun/fill + rim light and
  lower ambient/specular so the floor hotspot is not blown out;
  real-colour detail per issue #8 — yellow printed top plate/disc over
  black underside, black Elbow/brackets/profile and static
  shaft-support plate, white aluminium arms/rods; added a pick/place
  close-up camera sensor (`/closeup_cam`, 640x480). No collision,
  inertial, joint, plugin or trajectory values were touched: the
  dynamics elements of the generated SDF are identical to baseline
  (verified by stripping visual/light/sensor/scene elements and
  diffing; see PR).
- `scripts/main.py`: video is main view + vision inset (top right) +
  pick/place close-up inset (bottom right); HUD shows belt speed,
  sorted counts, live max torque vs the 1.40 N·m cap and live
  loop-closure error, tailed from the plugin's `control_log.csv`
  (columns tau0..2, closure_mm). `verified` is **not** shown live: it
  comes only from final cube poses in `run_result.json`, and the HUD
  says so. Delta Robot naming throughout.
- `scripts/make_assets.py`: presentation assets from a finished run.

## Honest limits
- Robot visuals are clean primitives in the real colours, not the STEP
  meshes: the STEP-derived meshes in `models/DeltaFixed` are grouped
  per assembly with a single material each, and their link-frame
  alignment against the dynamic links (rotated upper-arm frames,
  penalty-closure rods) cannot be verified without rendering. Adding
  unverified meshes would risk a misaligned robot in the presentation,
  so mesh visuals stay a follow-up once rendered side-by-side checks
  are possible. Collision/dynamics remain on the validated
  primitives/inertias either way — that separation is intentional.
- No real project photo is in the repo (Dash raised it with
  Remy/Taha), so the side-by-side colour still vs the real robot is
  pending that photo; colours follow the issue #8 specification, none
  invented.
- Suction = capped force model, loop closure = penalty constraint
  with measured error (unchanged, see README).

## Regenerate assets
```bash
./run.sh                          # seed 7 -> results/delta_gazebo.mp4 (1280x720 H.264)
python3 scripts/make_assets.py    # stills pick/carry/place, GIF, 1 fps contact sheet
```
Assets land in `results/assets/`. Penetration check sampling method:
inspect `contact_sheet_1fps.png` (one frame per second, whole run)
plus the pick/carry/place stills; report any visible penetration of
walls/floor/boxes in those sampled frames.

## Baseline to compare (Dash, issue #3, main @ 9589105)
Seed 7: sorted 6/6, pose-verified 6/6, 33.55 s, torque saturation
0.90% at 1.40 N·m, closure error mean 0.275 mm / max 2.704 mm.
Visual changes must not alter these beyond run-to-run tolerance;
re-run seed 7 before merge and compare `run_result.json`.
