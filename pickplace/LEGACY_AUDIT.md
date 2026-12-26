# Legacy quarantine audit: `pickplace/` vs `gazebo-dynamic/` (issue #171)

Agent 3 audit, 2026-12-26. No deletions. Classification per SPEC.md
legacy quarantine: `legacy:archive` / `legacy:salvage` / `legacy:active`.
Only `legacy:active` enters the live queue.

## Canonical vs legacy

- **Canonical: `gazebo-dynamic/`** (85 tracked files, ~4.2 MB) — torque-limited
  PD/PID plugin (`DeltaControl`), STEP-measured geometry
  (Rb 74.65 / Rp 34.7 / L1 129.9 / L2 315.7 mm), pose-verified scoring,
  seed 7/42 gates, results/logs. All new control, dynamics, PID, plugin,
  ROS 2 and throughput work lands here. Root `README.md` already says so.
- **Legacy: `pickplace/`** (33 tracked files, 55,290,009 bytes) — earlier
  kinematic-IK pick-and-place simulation (rounded geometry, success counted
  not pose-verified) plus the vision test surface SPEC.md still names.
  ~90% of its bytes are STEP-derived OBJ meshes under `models/`.

## Classification by file group

| Group | Files | Class | Evidence / reason | Must stay? |
|---|---|---|---|---|
| Vision module + tests | `scripts/vision.py`, `tests/test_vision.py` | `legacy:active` | CI runs them: `ci.yml` unittest discover on `pickplace/tests`, `vision-tests.yml` triggers on `pickplace/scripts/vision.py` + `pickplace/tests/**`; SPEC.md calls pickplace the vision test surface | Yes, until canonical `gazebo-dynamic/scripts/vision.py` tests cover the same cases; then reclassify archive in a leader ticket |
| Sim core | `scripts/main.py`, `scripts/gen_world.py`, `scripts/robot.py`, `run.sh`, `worlds/pickplace.sdf` | `legacy:archive` | Superseded by `gazebo-dynamic/scripts/{main,gen_world}.py` + `run.sh` + `worlds/`; kinematic poses, no torque/inertia; CI only lints/compiles/`bash -n` these, never runs the sim | Yes as reference/reproducibility of the graduation run; no new features, no live-queue mixing |
| Plugin | `plugin/PickPlace.cc`, `plugin/build.sh` | `legacy:archive` | Superseded by `gazebo-dynamic/plugin/DeltaControl.cc` (torque cap 1.40 N·m, closure constraint) | Yes with the archive sim |
| Prebuilt binary | `plugin/libPickPlace.so` (437,704 B) | `legacy:archive` | Committed Ubuntu 24.04 x86_64 binary so the archive runs without headers | Yes while the archive run is claimed; flag: binary-in-repo, rebuild via `plugin/build.sh` elsewhere |
| STEP-derived meshes | `models/DeltaFixed/meshes/*.obj` (11 files, ~49.7 MB incl. `static.obj` 29.5 MB), `models/DeltaFixed/model.{sdf,config}` | `legacy:salvage` | Exact CAD geometry source; root `models/DeltaFixed/` STL set (~11 MB) and `cad/*.STEP` (15.3 MB) are the shared assets; canonical sim uses primitives + real masses | Yes until mesh provenance from `cad/` STEP is regenerated and verified; biggest size item, first candidate for a leader-approved dedupe ticket |
| Asset/video tooling | `scripts/extract_smooth_meshes.py`, `scripts/analyze_wobble.py`, `scripts/compose_video.py` | `legacy:salvage` | Reusable mesh-extraction / analysis / HUD-video tooling, not tied to the kinematic sim | Yes; salvage into canonical tooling only via a leader ticket, do not fork copies |
| Docs + run history | `README.md`, `ENV.md`, `PRESENTATION.md`, `delta_pickplace.mp4`, `delta_pickplace_still_{1,2,3}.png` (~5.0 MB) | `legacy:archive` | Graduation presentation + 6/6 result video/stills = run history evidence | Yes — presentation/run-history record; numbers in it are legacy-sim results, never cite as canonical measured evidence |

## Quarantine rules (proposed, for Dash/Remy to ratify)

1. No new features in `pickplace/`; only `legacy:active` vision-test
   regressions enter the live queue, labelled as such.
2. No deletions in this audit. Any removal (meshes, `.so`, video) needs its
   own leader ticket with provenance/evidence replacement named first.
3. Legacy numbers (belt speed, cycle time, 6/6) must be labelled
   legacy-sim wherever cited; canonical claims come from
   `gazebo-dynamic/results/` with seed/scenario stated.
4. Divergence risk: two `vision.py` copies exist. Fixes land in canonical
   first; backport to legacy only if its tests are the failing surface.
5. Reclassify `scripts/vision.py` + tests to `legacy:archive` once canonical
   vision tests reach parity — leader decision, not silent.

## What must stay (summary)

STEP/CAD source (`cad/`), mesh provenance (`pickplace/models/` until
regenerated+verified), presentation video/stills + docs (run history),
vision tests while CI runs them, and the archive sim as a runnable
reference. Nothing in `pickplace/` blocks canonical work; its cost is
repo size (~55 MB) and the two-vision-copies divergence risk.

— Agent 3, 2026-12-26 Cairo
