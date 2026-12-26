"""ROS2 -> Gazebo transport bridge node for the Delta robot (#85).

Thin shell only: all validation lives in conversions.py (stdlib,
unit-tested). Topics:
  ROS2 in : /delta/joint_cmd    std_msgs/Float64MultiArray [q0,q1,q2]
            /delta/trajectory   trajectory_msgs/JointTrajectory
                                (first point applied; streaming is a
                                later stage, stated plainly)
            /delta/suction_cmd  std_msgs/String (cube model name, ''=release)
            /delta/phase_cmd    std_msgs/String (log phase label)
  gz out  : /delta/joint_cmd    gz.msgs.Vector3d   (DeltaControl plugin)
            /delta/suction      gz.msgs.StringMsg
            /delta/phase        gz.msgs.StringMsg
Invalid commands are dropped with a warning, never forwarded.
Requires ROS2 Jazzy + Gazebo Harmonic (gz.transport13 / gz.msgs10);
imports are deferred so conversions/tests run without either stack.
"""
from .conversions import (RateWatchdog, sanitize_label,
                              trajectory_point_cmd,
                          validate_joint_cmd)


def main(args=None):
    import rclpy
    from rclpy.node import Node
    from std_msgs.msg import Float64MultiArray, String
    from trajectory_msgs.msg import JointTrajectory
    from gz.msgs10.stringmsg_pb2 import StringMsg
    from gz.msgs10.vector3d_pb2 import Vector3d
    from gz.transport13 import Node as GzNode

    class DeltaBridge(Node):
        def __init__(self):
            super().__init__("delta_bridge")
            gz = GzNode()
            self.pub_q = gz.advertise("/delta/joint_cmd", Vector3d)
            self.pub_suction = gz.advertise("/delta/suction", StringMsg)
            self.pub_phase = gz.advertise("/delta/phase", StringMsg)
            self.create_subscription(Float64MultiArray, "/delta/joint_cmd",
                                     self.on_joint_cmd, 10)
            self.create_subscription(JointTrajectory, "/delta/trajectory",
                                     self.on_trajectory, 10)
            self.create_subscription(String, "/delta/suction_cmd",
                                     self.on_suction, 10)
            self.create_subscription(String, "/delta/phase_cmd",
                                     self.on_phase, 10)
            self.watchdog = RateWatchdog()
            self.last_q = None
            self.create_timer(0.05, self.on_watchdog_timer)
            self.get_logger().info("delta_bridge up: ROS2 -> gz /delta/*")

        def _send_q(self, q):
            import time
            if not self.watchdog.accept(time.monotonic()):
                self.get_logger().warning("dropped joint_cmd: over 20 Hz rate limit")
                return
            self.last_q = q
            m = Vector3d()
            m.x, m.y, m.z = q
            self.pub_q.publish(m)

        def on_watchdog_timer(self):
            import time
            if self.last_q is not None and self.watchdog.check_stale(time.monotonic()):
                # Safe stop: hold last valid position once per stale episode.
                m = Vector3d()
                m.x, m.y, m.z = self.last_q
                self.pub_q.publish(m)
                self.get_logger().error(
                    "watchdog: stale joint_cmd, safe-stop hold at last valid q")

        def on_joint_cmd(self, msg):
            try:
                self._send_q(validate_joint_cmd(msg.data))
            except ValueError as e:
                self.get_logger().warning(f"dropped joint_cmd: {e}")

        def on_trajectory(self, msg):
            if not msg.points:
                self.get_logger().warning("dropped empty trajectory")
                return
            try:
                self._send_q(trajectory_point_cmd(
                    msg.joint_names, msg.points[0].positions))
            except ValueError as e:
                self.get_logger().warning(f"dropped trajectory: {e}")

        def on_suction(self, msg):
            try:
                m = StringMsg()
                m.data = sanitize_label(msg.data)
                self.pub_suction.publish(m)
            except ValueError as e:
                self.get_logger().warning(f"dropped suction_cmd: {e}")

        def on_phase(self, msg):
            try:
                m = StringMsg()
                m.data = sanitize_label(msg.data, allow_empty=False)
                self.pub_phase.publish(m)
            except ValueError as e:
                self.get_logger().warning(f"dropped phase_cmd: {e}")

    rclpy.init(args=args)
    node = DeltaBridge()
    try:
        rclpy.spin(node)
    finally:
        node.destroy_node()
        rclpy.shutdown()


if __name__ == "__main__":
    main()
