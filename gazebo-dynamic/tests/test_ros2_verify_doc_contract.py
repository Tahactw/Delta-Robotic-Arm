"""Static contract for ROS2_VERIFY.md (Issue #442).

Text assertions only: pins the documented verify commands, referenced
paths (which must exist), topics, and expected-output markers, and that
the doc does not claim a live ROS2 runtime result.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DOC = GD / "ROS2_VERIFY.md"


class Ros2VerifyDocContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = DOC.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", cls.text)

    def test_documented_verify_commands(self):
        self.assertIn("python3 scripts/ros2_verify.py", self.text)
        self.assertIn("--self-test", self.text)

    def test_referenced_paths_exist(self):
        for rel in ("scripts/ros2_verify.py", "scripts/main.py",
                    "plugin/DeltaControl.cc", "hardware_interface.json",
                    "worlds/pickplace.sdf", "run.sh"):
            self.assertIn(rel, self.text)
            self.assertTrue((GD / rel).exists(), rel)

    def test_documented_topics_and_markers(self):
        for topic in ("/delta/joint_cmd", "/delta/suction", "/delta/phase",
                      "/model/conveyor/link/belt/track_cmd_vel"):
            # Exact token: /delta/joint_cmdx must not satisfy joint_cmd.
            self.assertRegex(self.text, re.escape(topic) + r"(?![A-Za-z0-9_])")
        for marker in ("PASS", "WARN", "Vector3d", "StringMsg"):
            self.assertIn(marker, self.text)

    def test_no_live_ros2_runtime_claim(self):
        # The doc's own stated scope: static check, nothing was run, and
        # no ROS2 layer exists yet. Pin that wording so a future edit
        # cannot silently upgrade it to a live-result claim.
        self.assertIn("بلا أي محاكاة", self.flat)
        self.assertIn("لم يُشغَّل Gazebo أو ROS2", self.flat)
        self.assertIn("لا توجد طبقة ROS2 بعد", self.flat)


if __name__ == "__main__":
    unittest.main()
