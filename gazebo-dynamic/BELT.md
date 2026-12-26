# Belt bridge (#146)

ROS2 `/delta/belt_cmd_vel` (`std_msgs/Float64`, m/s, validated [-1, 1]
matching TrackController min/max_velocity in gen_world.py) ->
delta_bridge -> gz `/model/conveyor/link/belt/track_cmd_vel`
(`gz.msgs.Double`) -> gz-sim TrackController on conveyor/belt link.
Invalid (non-finite, bool, out of range) commands dropped with warning.
Default scenario belt speed remains 0.10 m/s (gen_world.py); this bridge
only forwards explicit commands. Dynamics evidence (compile+seed7/42)
is the Dash gate before merge.
