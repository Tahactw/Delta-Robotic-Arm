"""ROS2 -> Gazebo transport bridge node for the Delta robot (#85).

Thin shell only: all validation lives in conversions.py (stdlib,
unit-tested). Topics:
  ROS2 in : /delta/joint_cmd    std_msgs/Float64MultiArray [q0,q1,q2]
            /delta/trajectory   trajectory_msgs/JointTrajectory
                                (first point applied; streaming is a
                                later stage, stated plainly)
            /delta/suction_cmd  std_msgs/String (cube model name, ''=release)
            /delta/phase_cmd    std_msgs/String (log phase label)
            /delta/estop        std_msgs/Bool (latched e-stop, #153)
            /delta/belt_cmd_vel std_msgs/Float64 m/s in [-1, 1] (#146)
  gz out  : /delta/joint_cmd    gz.msgs.Vector3d   (DeltaControl plugin)
            /delta/suction      gz.msgs.StringMsg
            /delta/phase        gz.msgs.StringMsg
            /delta/estop        gz.msgs.Boolean
            /model/conveyor/link/belt/track_cmd_vel  gz.msgs.Double
Invalid commands are dropped with a warning, never forwarded.
Requires ROS2 Jazzy + Gazebo Harmonic (gz.transport13 / gz.msgs10);
imports are deferred so conversions/tests run without either stack.
"""
from .conversions import (joint_cmd_vector3d, phase_cmd, suction_cmd,
                          trajectory_point_cmd, validate_joint_cmd)
from .conversions import (BELT_GZ_TOPIC, sanitize_label, trajectory_point_cmd,
                          validate_belt_cmd, validate_joint_cmd)


def main(args=None):
    import rclpy
    from rclpy.node import Node
    from std_msgs.msg import Bool, Float64, Float64MultiArray, String
    from trajectory_msgs.msg import JointTrajectory
    from gz.msgs10.boolean_pb2 import Boolean
    from gz.msgs10.double_pb2 import Double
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
            self.pub_estop = gz.advertise("/delta/estop", Boolean)
            self.pub_belt = gz.advertise(BELT_GZ_TOPIC, Double)
            self.create_subscription(Float64MultiArray, "/delta/joint_cmd",
                                     self.on_joint_cmd, 10)
            self.create_subscription(JointTrajectory, "/delta/trajectory",
                                     self.on_trajectory, 10)
            self.create_subscription(String, "/delta/suction_cmd",
                                     self.on_suction, 10)
            self.create_subscription(String, "/delta/phase_cmd",
                                     self.on_phase, 10)
            self.create_subscription(Bool, "/delta/estop", self.on_estop, 10)
            self.create_subscription(Float64, "/delta/belt_cmd_vel",
                                     self.on_belt, 10)
            self.get_logger().info("delta_bridge up: ROS2 -> gz /delta/*")

        def _send_q(self, q):
            m = Vector3d()
            fields = joint_cmd_vector3d(q)
            m.x, m.y, m.z = fields["x"], fields["y"], fields["z"]
            self.pub_q.publish(m)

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
                m.data = suction_cmd(msg.data)
                self.pub_suction.publish(m)
            except ValueError as e:
                self.get_logger().warning(f"dropped suction_cmd: {e}")

        def on_phase(self, msg):
            try:
                m = StringMsg()
                m.data = phase_cmd(msg.data)
                self.pub_phase.publish(m)
            except ValueError as e:
                self.get_logger().warning(f"dropped phase_cmd: {e}")

        def on_estop(self, msg):
            m = Boolean(); m.data = bool(msg.data); self.pub_estop.publish(m)
            self.get_logger().warning(f"estop={m.data}")

        def on_belt(self, msg):
            try:
                m = Double(); m.data = validate_belt_cmd(msg.data)
                self.pub_belt.publish(m)
            except ValueError as e:
                self.get_logger().warning(f"dropped belt_cmd_vel: {e}")

    rclpy.init(args=args)
    node = DeltaBridge()
    try:
        rclpy.spin(node)
    finally:
        node.destroy_node()
        rclpy.shutdown()


if __name__ == "__main__":
    main()
