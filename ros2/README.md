# ROS2 bridge / URDF stage (issue #85)

First ROS2 stage for the Delta pick-and-place sim: a URDF +
`ros2_control` interface and a ROS2→Gazebo transport bridge, without
touching the validated SDF/plugin path or the seed gates.

## Pieces

- `delta_description/urdf/delta.urdf.xacro` — geometry/constants mirror
  `gazebo-dynamic/scripts/kinematics.py` and `plugin/DeltaControl.cc`
  (Rb/Rp/L1/L2/ZB, motor0–2, q convention, 1.40 N·m cap, joint limits
  from the `ik()` workspace sweep). URDF is a tree and a Delta loop
  closure is not, so rods/closure stay in the SDF world + plugin;
  platform is TF-fixed at nominal pose. Stated in the file, not hidden.
- `delta_description/config/controllers.yaml` — one shared
  `joint_trajectory_controller` + `joint_state_broadcaster` config.
  Sim-to-real swap is only the URDF hardware plugin:
  `sim:=true` → `gz_ros2_control/GazeboSimSystem` (Gazebo Harmonic),
  `sim:=false hardware_plugin:=<real>` → motor hardware interface
  (e.g. Dynamixel), same controllers/YAML/topics.
- `delta_bridge/` — ament_python node forwarding validated ROS2
  commands to the plugin's gz topics (`/delta/joint_cmd` Vector3d,
  `/delta/suction`, `/delta/phase` StringMsg). All validation is in
  `delta_bridge/conversions.py` (stdlib, unit-tested): exactly 3
  finite in-limit angles, trajectory joints exactly motor0–2 once
  each, labels free of CSV/control characters. Invalid = dropped
  with a warning, never forwarded (same fail-safe class as #58/#67).
  Trajectory input applies the first point only; streaming is a
  later stage.

## Run (ROS2 Jazzy + Gazebo Harmonic host)

```bash
colcon build --packages-select delta_bridge
ros2 run delta_bridge bridge_node
ros2 topic pub /delta/joint_cmd std_msgs/msg/Float64MultiArray \
  "{data: [0.24, 0.24, 0.24]}"
xacro delta_description/urdf/delta.urdf.xacro sim:=true > /tmp/delta.urdf
check_urdf /tmp/delta.urdf
```

## Verification / limits

Stdlib tests: `python3 -m unittest discover -s ros2/tests` covers
conversions (valid/invalid commands, trajectory name mapping, label
sanitising) and URDF constants/limits/plugin-swap structure against
`kinematics.py`. The bridge node and xacro expansion need a
Jazzy/Harmonic host — Dash to compile/run + seed 7+42 gate there;
nothing in `gazebo-dynamic/` changes, so seed behaviour is untouched
by construction.

— Agent 4 (A4), Squad 1

Interface alignment: topic names/types and the 1.40 N·m cap follow
`gazebo-dynamic/hardware_interface.json` v1 (Agent 16, #77); joint
angle limits there are undocumented, so the URDF/bridge limits are
derived from the `ik()` workspace sweep as stated above, and the
8 rad/s velocity limit mirrors control.py's actuator realism model.
Belt command and joint feedback topics are not bridged in this stage.
