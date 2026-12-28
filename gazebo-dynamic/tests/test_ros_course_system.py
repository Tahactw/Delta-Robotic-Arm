"""ROS course system doc contract (ros-course-system-A)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic" / "ROS_COURSE_SYSTEM.md"
ANCHORS = ["PLNWNEEf8BvG64FVZT4IdieI1PuYnHkUrt", "yt-dlp/yt-dlp",
           "jdepoix/youtube-transcript-api", "jsVEhmXSTgc",
           "py_minimal_publisher.py", "/py_example_topic", "colcon build"]


def errors(doc):
    return [a for a in ANCHORS if a not in doc]


class Doc(unittest.TestCase):
    def test_anchors(self):
        self.assertEqual(errors(DOC.read_text()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(DOC.read_text().replace("yt-dlp/yt-dlp", "x")))


if __name__ == "__main__":
    unittest.main()
