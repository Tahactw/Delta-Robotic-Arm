"""ROS2.md referenced-path + honest-limit anchors (#868). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic" / "ROS2.md"
ANCHORS = [
    "ROS2 Jazzy + Gazebo Harmonic",
    "لا تكامل تشغيلي مثبت",      # operational integration not yet proven
    "seed 7+42",
    "لم تُجرَ بعد",               # ROS2-layer gate not yet run
    "1.40",
]


def links(text):
    return [t for t in re.findall(r"\]\(([^)]+)\)", text)
            if not t.startswith(("http://", "https://", "#"))]


def errors(text, exists):
    errs = [f"ROS2.md link target missing: {t}" for t in links(text) if not exists(t)]
    errs += [f"ROS2.md honest-limit anchor missing: {a}" for a in ANCHORS if a not in text]
    return errs


class Ros2Doc(unittest.TestCase):
    def setUp(self):
        self.text = DOC.read_text()

    def test_links_and_limits(self):
        self.assertGreaterEqual(len(links(self.text)), 8)
        self.assertEqual(errors(self.text,
                                lambda t: (DOC.parent / t).exists()), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace("](README.md)", "](MISSING.md)"),
                               lambda t: (DOC.parent / t).exists()))
        self.assertTrue(errors(self.text.replace("لا تكامل تشغيلي مثبت", ""),
                               lambda t: (DOC.parent / t).exists()))


if __name__ == "__main__":
    unittest.main()
