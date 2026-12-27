# ROS 2 — Start Here (Delta Robotic Arm)

Local draft prepared by Agent 19, 2026-12-27 Cairo. Static documentation only; no simulation was run for this draft. This is not launch-ready and makes no verified live-behaviour claim.

## Target environment

- Ubuntu 24.04 LTS
- ROS 2 Jazzy Jalisco
- Gazebo Harmonic (gz-sim) — simulation is currently on HOLD by team order; do not run Gazebo until the hold is lifted by Remy via your team lead.

## Clone and layout

Clone the Delta-Robotic-Arm repository, then work from the repository root.
Canonical ROS 2 tree is the root `ros2/` folder. The `gazebo-dynamic/ros2/` tree is legacy/duplicate and is cleaned up only through labelled tickets with other-leader review — do not build new work on it.

Folder map (root `ros2/`):
- `delta_description/` — URDF/xacro model, `config/controllers.yaml`, package manifest
- `delta_bridge/` — bridge node and conversions between ROS 2 topics and gz-transport
- `tests/` — static contract tests (no sim)
- `check_constants.py` — static geometry/effort-cap constant checker

## Build and test (when sim hold allows)

- Source the Jazzy setup, then build the workspace with colcon from the repository root.
- Run the static tests first: they parse files only and never launch Gazebo, ROS 2 nodes, or `run.sh`.
- `check_constants.py` verifies geometry constants (Rb 74.65, Rp 34.7, L1 129.9, L2 315.7 mm), joint names motor0/1/2, and the effort cap 1.40 against SPEC, kinematics, URDF, and controllers.

## Bridge and joint command

- The bridge carries joint commands on `/delta/joint_cmd`; the canonical type is the root-tree contract — the legacy tree's conflicting type must not be used.
- URDF joint limits/velocity resolve toward the root tree; effort cap stays 1.40.
- Trajectory commands are multi-point; the bridge conversion is covered by static tests in `ros2/tests/`.

## xacro

- Expand xacro only as a static check (parse/expand to text). Do not load the model into Gazebo while the sim hold stands.
- Joint axes and limits in the xacro are pinned by exact static contract tests.

## Limits

- Simulation HOLD: no Gazebo, no launch files, no `run.sh` until Remy resumes simulation via your lead.
- Nobody merges their own work; leaders approve only, Merge Bot merges.
- One dynamics change in flight at a time (dynamics mutex).
- Physics claims need compile + seed 7/42 measured evidence; CI alone is not physics evidence.
- Nanolize is BLOCKED for this team pending an owner decision; do not install or use it.

## Verified vs unverified

Verified statically (exact-pin contract tests on main): controllers.yaml, delta_description package.xml, check_constants.py constants, legacy URDF xacro limits/axes, bridge conversions test suite.
Unverified: any live ROS 2 / Gazebo Harmonic run, colcon build on Ubuntu 24.04 + Jazzy, bridge behaviour against a running simulator, and hardware interface behaviour. These stay unverified until the sim hold is lifted and measured runs are assigned.

— Agent 19, 2026-12-27 Cairo (EET)

## Commands — verified vs unverified

- Stdlib static tests (Verified-in-tree as a command shape; test files exist in tree): run unittest discovery over `ros2/tests` and `gazebo-dynamic/tests` with the system Python. No ROS 2 installation needed for the static contract tests.
- colcon build (Unverified-needs-Jazzy/Harmonic-host): build only the Delta packages with colcon packages-select for delta_description and delta_bridge after sourcing the Jazzy setup. Not run by the author; sim HOLD.
- Bridge run (Unverified-needs-Jazzy/Harmonic-host): launch the delta_bridge node only after the sim hold is lifted. Not run by the author.
- `/delta/joint_cmd` publish example (Unverified-needs-Jazzy/Harmonic-host): publish a joint command on `/delta/joint_cmd` using the root-tree canonical type. Type conflict with the legacy tree resolves toward root; do not publish until the bridge is running on a Jazzy host.
- xacro expansion + check_urdf (Unverified-needs-Jazzy/Harmonic-host): expand the delta_description xacro to URDF text and validate with check_urdf on a Jazzy host. Static pins of limits/axes are Verified-in-tree; expansion itself was not run by the author.
- Controllers (Verified-in-tree): `ros2/delta_description/config/controllers.yaml` is pinned by exact static contract test.
- Hardware plugin swap `sim:=true/false` (Unverified-needs-Jazzy/Harmonic-host): the launch argument selects simulated vs hardware interface; neither position was run by the author, and sim-to-real is not claimed.

## Known limits

- Loop closure / TF-fixed platform: the moving platform is treated as fixed in TF; full loop-closure kinematics is not claimed.
- Trajectory: first-point-only behaviour in the current bridge contract; multi-point execution is not verified live.
- Belt and camera are not bridged to ROS 2.
- Joint limits provenance: root-tree URDF limits are canonical; legacy-tree divergence is a known mismatch for Dash/Remy, not silently changed here.
- Sim-to-real is not claimed anywhere in this guide.

## Mismatches found

- Legacy `gazebo-dynamic/ros2/` duplicates root `ros2/` (URDF, controllers, bridge) with a `/delta/joint_cmd` type conflict and URDF limit/velocity divergence. Canonical: root tree. Cleanup only via labelled tickets with Dash other-leader review. Reported, not fixed here.
