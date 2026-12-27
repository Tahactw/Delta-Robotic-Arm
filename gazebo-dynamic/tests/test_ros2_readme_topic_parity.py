"""ros2 README topic-set parity (#812). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def delta_topics(path):
    return set(re.findall(r"/delta/[a-z_]+",
                          path.read_text(encoding="utf-8")))


class ReadmeTopicParity(unittest.TestCase):
    def test_exact_topic_sets_per_file(self):
        self.assertEqual(delta_topics(ROOT / "ros2" / "README.md"),
                         {"/delta/joint_cmd", "/delta/suction",
                          "/delta/phase"})
        self.assertEqual(
            delta_topics(ROOT / "gazebo-dynamic" / "ros2" / "README.md"),
            {"/delta/joint_cmd"})

    def test_common_joint_cmd_anchor(self):
        root = delta_topics(ROOT / "ros2" / "README.md")
        gd = delta_topics(ROOT / "gazebo-dynamic" / "ros2" / "README.md")
        self.assertEqual(root & gd, {"/delta/joint_cmd"})


if __name__ == "__main__":
    unittest.main()
