"""ROS2 -> Gazebo transport bridge node for the Delta robot (#85).

Thin shell only: all validation lives in conversions.py (stdlib,
unit-tested). Topics:
  ROS2 in : /delta/joint_cmd    std_msgs/Float64MultiArray [q0,q1,q2]
            /delta/trajectory   trajectory_msgs/JointTrajectory
                                (all points executed in order at
                                their time_from_start; a new
                                trajectory/joint_cmd preempts pending
                                points)
            /delta/suction_cmd  std_msgs/String (cube model name, ''=release)
            /delta/phase_cmd    std_msgs/String (log phase label)
  gz out  : /delta/joint_cmd    gz.msgs.Vector3d   (DeltaControl plugin)
            /delta/suction      gz.msgs.StringMsg
            /delta/phase        gz.msgs.StringMsg
Invalid commands are dropped with a warning, never forwarded.
Requires ROS2 Jazzy + Gazebo Harmonic (gz.transport13 / gz.msgs10);
imports are deferred so conversions/tests run without either stack.
"""
from .conversions import (sanitize_label, trajectory_schedule,
                          validate_joint_cmd)


def main(args=None):
    import threading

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
            self._timers = []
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
            self.get_logger().info("delta_bridge up: ROS2 -> gz /delta/*")

        def _send_q(self, q):
            m = Vector3d()
            m.x, m.y, m.z = q
            self.pub_q.publish(m)

        def _cancel_pending(self):
            for timer in self._timers:
                timer.cancel()
            self._timers = []

        def on_joint_cmd(self, msg):
            try:
                q = validate_joint_cmd(msg.data)
                self._cancel_pending()
                self._send_q(q)
            except ValueError as e:
                self.get_logger().warning(f"dropped joint_cmd: {e}")

        def on_trajectory(self, msg):
            try:
                schedule = trajectory_schedule(
                    msg.joint_names,
                    [(pt.positions,
                      pt.time_from_start.sec
                      + pt.time_from_start.nanosec * 1e-9)
                     for pt in msg.points])
            except ValueError as e:
                self.get_logger().warning(f"dropped trajectory: {e}")
                return
            self._cancel_pending()
            delay = 0.0
            for step_delay, q in schedule:
                delay += step_delay
                if delay <= 0:
                    self._send_q(q)
                else:
                    timer = threading.Timer(delay, self._send_q, [q])
                    timer.daemon = True
                    timer.start()
                    self._timers.append(timer)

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
