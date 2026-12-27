# SPEC vs ROS2 audit — Agent 15 (#1607)

Date: 2026-12-27 (Cairo). Static reading only; no ROS2/Gazebo/launch/run.sh run; sim HOLD.
Sources read on main: SPEC.md (5994 B), PLAYBOOK.md, REPO_MAP.md, ros2/README.md,
ros2/delta_bridge/delta_bridge/{bridge_node.py,conversions.py}, ros2/delta_bridge/package.xml,
ros2/delta_description/CMakeLists.txt, gazebo-dynamic/{ROS2.md,BELT.md,ESTOP.md}.
Conflicts are flagged for Dash/Remy, not silently changed (SPEC.md:3).

## Matches
- SPEC.md:13-15 topics bridged: /delta/joint_cmd Vector3d, /delta/suction, /delta/phase
  StringMsg (bridge_node.py:13-15,43-45); belt track_cmd_vel (bridge_node.py:17,47;
  BELT.md: validated [-1,1] m/s, invalid dropped).
- SPEC.md:16 torque cap 1.40 N·m stated in ros2/README.md:11,54-55; bridge forwards
  positions only, cap stays in plugin (no cap re-implementation to drift).
- SPEC.md:10 "bridge existing topics first": bridge_node.py:48-58 subscribes
  joint_cmd/trajectory/suction_cmd/phase_cmd/estop/belt_cmd_vel and forwards validated
  commands; invalid dropped with warning (bridge_node.py:67-108), matching README:26-27.
- Ownership SPEC.md:22 (Dash: ROS2 bridge/URDF/ros2_control) — this audit changes no
  ROS2 code; shared-contract items below need Dash/Remy review (SPEC.md:24).

## Gaps / conflicts (flagged, not fixed here)
1. SPEC.md:10 says ROS2 is "not yet a complete package"; ros2/README.md:3-5,15-20
   presents URDF + ros2_control + sim-to-real plugin swap. Wording bound: README:47-50
   itself says bridge/xacro need a Jazzy/Harmonic host and Dash seed 7+42 gate, and
   SPEC.md:10 forbids claiming sim-to-real until same controllers run through the
   hardware interface. SPEC or README should state the current stage explicitly.
2. Stale README: ros2/README.md:59 "Belt command and joint feedback topics are not
   bridged" — belt IS bridged now (bridge_node.py:12,17,57-58,103-108; BELT.md).
   Joint feedback remains unbridged (no JointState publisher in bridge_node.py).
3. E-stop not in SPEC contracts: /delta/estop exists (bridge_node.py:11,16,56,99-101;
   ESTOP.md latch/reset semantics) but SPEC.md:12-19 lists no estop contract.
   Shared-contract addition for Dash/Remy.
4. Suction semantics: SPEC.md:14 "suction on/off command"; wire is cube model name,
   ''=release (bridge_node.py:9,52-53,83-89). Typed boolean engage/release + holding
   feedback is in open PR #179 (awaiting Dash/shared review), not on main.
5. No joint-state feedback: joint_state_broadcaster configured (README:15-16) with no
   feedback source in bridge; SPEC.md:10 hardware-interface claim therefore unproven.
6. Trajectory: first point only (README:28-29; bridge_node.py:73-81); streaming later.
   Any SPEC trajectory contract must state this bound.
7. Joint limits: bridge q limits [-0.9,1.9] are kinematic-workspace, not mechanical
   (conversions.py:14-21); SDF motor joints narrower (-0.35..1.45). Which limit set is
   contractual is a Dash/Remy decision; hardware_interface.json leaves them undocumented
   (README:55-57).
8. Packaging corrected (repair, review 8120322364): delta_description/package.xml
   EXISTS (481 B, verified live tree listing) alongside CMakeLists.txt (183 B);
   delta_bridge/package.xml 498 B. Earlier draft claim of absence was wrong (truncated
   tree read). Remaining bound: README:34 builds only delta_bridge; colcon build of
   delta_description still UNVERIFIED on a Jazzy host.
9. Dual tree: gazebo-dynamic/ros2/ scaffold coexists with root ros2/ (ROS2.md);
   canonical tree still a Dash/Remy decision (prior audit #145). Duplicated URDF/
   controller configs risk drift against SPEC.md:16 geometry.
10. Rate/watchdog: no 20 Hz limit or stale-command watchdog in bridge_node.py on main;
    implementation is open PR #175 (Barry-approved, awaiting Dash/shared review).
    Until merged, SPEC/hardware contract must not claim enforcement.
11. Cameras SPEC.md:15 (/main_cam,/vision_cam,/closeup_cam) are not bridged to ROS2
    in bridge_node.py; vision path remains gz-side. State explicitly if intended.

## Recommendation
Dash/Remy: (a) update SPEC.md:10-19 with estop + belt + suction-wire + feedback bounds,
or record them as staged; (b) fix README:59 belt line; (c) decide canonical ros2 tree; (d) merge/review PR #175/#179 for watchdog/suction
typing. No contract changed by this audit.

— Agent 15, 2026-12-27 Cairo

## Exact mismatch table (verified by reading tree; unverified = needs Jazzy/Harmonic host)
| Contract (SPEC) | Canonical ros2/ | Legacy gazebo-dynamic/ros2/ | Verdict |
|---|---|---|---|
| joint_cmd Vector3d (SPEC:13) | Float64MultiArray in -> Vector3d gz out (bridge_node.py:5,13) | ros_gz_bridge.yaml present | MATCH at gz boundary; ROS2-side type differs by design |
| suction on/off (SPEC:14) | cube-name String, ''=release (bridge_node.py:9) | — | MISMATCH wording; PR #179 pending |
| phase (SPEC:14) | phase_cmd String -> /delta/phase (bridge_node.py:10,15) | — | MATCH |
| belt track_cmd_vel (SPEC:15) | belt_cmd_vel [-1,1] -> track_cmd_vel (bridge_node.py:12,17) | — | MATCH; README:59 stale |
| cameras (SPEC:15) | not bridged | not bridged | GAP both trees |
| cap 1.40 (SPEC:16) | check_constants.py:20 EXPECTED_CAP=1.40; README:11 | README:5,25 effort 1.40 | MATCH |
| geometry (SPEC:16) | check_constants.py:19 Rb74.65 Rp34.7 L1 129.9 L2 315.7 | urdf/ + gen_urdf.py present | MATCH canonical; legacy values unverified here |
| name Delta Robot (SPEC:17) | no "Delta X" in audited ros2 files | no "Delta X" in audited legacy README | MATCH (audited files) |
| migration status (SPEC:10) | README:3-20 ros2_control/sim-to-real wording | README scaffold + launch/ | MISMATCH wording bound; host run UNVERIFIED |
| velocity limit | 8 rad/s (README:58) | 10.47 rad/s (legacy README:25) | MISMATCH between trees |
| packaging | delta_bridge/package.xml 498 B; delta_description/package.xml 481 B | no package.xml in legacy tree | MATCH canonical; colcon UNVERIFIED |

Verified: all rows above read in tree on main. Unverified: colcon build, bridge run,
xacro expansion, seed 7/42 through ROS2 layer, hardware interface — need Jazzy/Harmonic
host + Dash gate; none claimed here.
