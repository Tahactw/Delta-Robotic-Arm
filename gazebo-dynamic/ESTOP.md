# E-stop runbook (#153)

Topic: `/delta/estop` — ROS2 `std_msgs/Bool`, gz `gz.msgs.Boolean`.

- Engage: publish `true`. Latched in DeltaControl plugin: motor torque
  forced to 0, integrator cleared, suction released, joint/suction
  commands ignored while latched.
- Reset: publish explicit `false`, then re-send joint/suction commands
  (commands sent while latched are dropped, not queued).
- Bridge: `delta_bridge` forwards ROS2 `/delta/estop` to gz `/delta/estop`.
- Verify: plugin stderr `[DeltaControl] estop=1`; control log tau columns 0.
- Physics evidence (seed7/42, spin, suction-lateral) is the Dash gate;
  CI/static tests alone do not prove the halt in sim.
