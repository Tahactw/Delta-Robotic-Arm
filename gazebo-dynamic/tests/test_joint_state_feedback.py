"""Static contract checks for joint-state feedback (#148). No Gazebo needed."""
import os
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
PLUGIN = os.path.join(ROOT, "gazebo-dynamic", "plugin", "DeltaControl.cc")
SPEC = os.path.join(ROOT, "SPEC.md")


class TestJointStateFeedback(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plugin = open(PLUGIN).read()
        cls.spec = open(SPEC).read()

    def test_topics_advertised_and_published(self):
        for topic in ("/delta/joint_position", "/delta/joint_velocity"):
            self.assertIn(f'Advertise<msgs::Vector3d>("{topic}")', self.plugin)
            self.assertIn(topic, self.spec)
        self.assertIn("jointPosPub_.Publish(pos)", self.plugin)
        self.assertIn("jointVelPub_.Publish(vel)", self.plugin)

    def test_measured_not_desired_and_finite_guarded(self):
        self.assertIn("pos.set_x(q[0])", self.plugin)
        self.assertIn("vel.set_x(qd[0])", self.plugin)
        self.assertNotIn("pos.set_x(qdes[0])", self.plugin)
        self.assertIn("std::isfinite(q[0])", self.plugin)
        self.assertIn("std::isfinite(qd[0])", self.plugin)

    def test_rate_limited_100hz(self):
        self.assertIn("t - lastJointState_ >= 0.01", self.plugin)


if __name__ == "__main__":
    unittest.main()
