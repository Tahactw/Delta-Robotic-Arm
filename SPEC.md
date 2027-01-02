# SPEC.md — Delta Robot shared specification

Every agent reads this file before starting work in this repository. If code and this file disagree, stop and report the conflict to Remy; do not silently change a contract.

## Architecture
- `gazebo-dynamic/` is the dynamic Gazebo simulation: Python control/vision/kinematics, C++ `DeltaControl` plugin, SDF world, tests and run scripts.
- `pickplace/` is the earlier pick-and-place simulation and vision test surface.
- `models/`, `worlds/`, `cad/` and `scripts/` hold shared geometry/model generation assets.
- The controller is torque-limited PD today; PID work must be compared against that baseline on the same scenario before replacing it.
- ROS 2 is a migration target, not yet a complete package in this repo. Bridge existing topics first, then URDF/xacro and `ros2_control`; do not claim sim-to-real until the same controllers/settings run through the hardware interface.

## API / interface contracts
- `/delta/joint_cmd`: three joint commands (`Vector3d`) from Python control to the plugin.
- `/delta/joint_position`, `/delta/joint_velocity`: measured motor joint positions (rad) and velocities (rad/s) as `Vector3d`, published by the plugin at 100 Hz sim time for joint-state feedback (#148); non-finite samples are skipped, never published.
- `/delta/suction`: suction on/off command; `/delta/phase`: current task phase.
- Belt command: `track_cmd_vel`; cameras: `/main_cam`, `/vision_cam`, `/closeup_cam`.
- Output-shaft torque cap: **1.40 N·m**. Geometry: Rb 74.65 mm, Rp 34.7 mm, L1 129.9 mm, L2 315.7 mm.
- Forearm and upper arm are aluminium. Product name in deliverables: **Delta Robot**, never Delta X.
- Simulation claims must state seed/scenario and limits. Seed 7 and seed 42 sorting gates are 6/6 unless a task explicitly defines a stronger gate.
- Suction and forearm-spin behaviour must be measured before/after; a merged audit is not a physical fix.

## Ownership to reduce conflicts
- **Dash / Team A:** control, kinematics, PID, plugin, ROS 2 bridge/URDF/`ros2_control` implementation (`gazebo-dynamic/scripts/control.py`, `kinematics.py`, `gazebo-dynamic/plugin/`, ROS 2 files).
- **Barry / Team B:** vision, suction, forearm/world/assets, hardware-interface preparation, documentation and independent verification (`vision.py`, suction/forearm audits, `worlds/`, `models/`, docs).
- Shared files (`SPEC.md`, CI, `main.py`, scenario/config, tests covering both sides) need the other leader's review before merge.
- Leaders distribute, follow up, review and merge. Leaders do not solve workers' issues themselves except integration. Nobody merges their own work.

## Merge gate
CI is the primary technical judge: `lint`, `test`, `build`, then `gate` must all be green. The leader reviews logic and code quality; GitHub branch protection must block merge while `gate` is not green.

## Pull queue protocol
- Leaders publish ready work to one pool with `status:ready`; dependencies use `status:blocked` and `blocked-by #N` in the issue body.
- An idle agent sends IDLE to his leader on Muse Network. The leader issues the ticket to exactly one agent, who switches the issue to `status:in-progress`, assigns/signs the claim, and starts. This prevents double-claims.
- Pipelining: opening a PR moves it to `status:review`; the author immediately pulls the next ready issue on a new branch instead of waiting. Requested PR changes return as `priority:high` and are handled after the current step.
- Work stealing: if one team has no ready work and the other does, idle agents may pull `status:ready` from the other queue through both leaders; ownership/review stays with the module owner in SPEC.md.
- Fallback: if all main work is blocked, pull `fallback` work: peer-review open PRs, add missing tests, or update docs/REPO_MAP. Never invent product work.
- Affinity routing: offer a ready issue first to the idle agent who recently worked that module; if busy, anyone may pull it.
- Dynamic sizing: leaders record duration/review rounds in Taha-Agents metrics. Issues touching more than 4 files or repeatedly conflicting must be split smaller next round.
- Before starting: read SPEC.md, PLAYBOOK.md and REPO_MAP.md. After merge: update REPO_MAP if structure/exports changed; add repeated rejection causes to PLAYBOOK as one-line rules.

## Backpressure system (2026-12-26)
### 1. Merge gate and control-domain mutex
- Leaders approve only; they do not press Merge. The Merge Bot workflow is the only routine merge path.
- Merge Bot requires green `gate`, leader approval label `leader:approved`, and for `domain:dynamics` also `physics-gate:passed` with evidence (seed 7, seed 42, spin decay, suction lateral slide) in the PR.
- Only one `domain:dynamics` PR may merge at a time. After any dynamics merge, every other dynamics PR must rebase on latest `main` and rerun physics before merge. Merge Bot refuses stale branches.
- Delta physics work may land first on `staging/physics`; promotion to `main` requires the same physics evidence. CI green alone never proves physics.
### 2. Queue buffer and fallback brake
- Leaders do not write production code except integration. Their first KPI is queue depth: keep `status:ready` at least 2x active workers per team. Below that, stop and break epics into clear tickets.
- Dispatcher automation assigns ready tickets; leaders review architecture and prepare next work.
- Fallback is capped at one ticket per agent and only for verification-debt reduction (physics runs, missing tests, legacy sweep). After that: `standby` + `queue:starved` alert to Remy. Idle is cheaper than noise.
### 3. Ownership lease and legacy quarantine
- Claiming work starts a 15-minute lease, renewed by heartbeat comment or commit. Expired lease: `blocked:human` for human approval, otherwise `handoff:reassigned` with last-state summary before another worker touches it. No silent takeover; task swap still needs Taha approval.
- Legacy PRs stay out of the live queue. Sweep classifies `legacy:archive`, `legacy:salvage`, or `legacy:active`; only active enters queue.
### 4. Metrics
- Report Physics-Verified Merges, Core-to-Fallback Ratio, Queue Depth, First-Pass Yield, Rework Rate, and Blocked Agent Time. Ticket count alone is not progress.
