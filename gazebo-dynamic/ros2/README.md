# ros2_control prep (#86)

Prep stage only — no dynamics/behaviour change, no hardware yet.

- `urdf/delta.urdf.xacro` — 3 motor joints (effort cap 1.40 N·m, mirroring
  `plugin/DeltaControl.cc`) + suction gpio; `mock_components` plugin for
  bring-up. TODO: real `DeltaHardwareInterface`.
- `config/controllers.yaml` — joint_state_broadcaster +
  joint_trajectory_controller (position command, 200 Hz manager).
- `launch/delta_control.launch.py` — spawner stub (sim/mock).

Next stages: gz_ros2_control sim integration, hardware interface over the
motor drivers, suction gpio wiring, seed 7+42 gate in ROS2 sim (Dash).
