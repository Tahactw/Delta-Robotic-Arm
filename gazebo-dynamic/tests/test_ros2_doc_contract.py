"""ROS2.md vs bridge yaml static contract (Issue #264). Stdlib only.

Every repo path named in gazebo-dynamic/ROS2.md must exist, any
documented /delta/... topic must be a bridge yaml ros_topic_name,
and the no-runtime-claim wording must stay. Static only.
"""
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
DOC = os.path.join(ROOT, "gazebo-dynamic", "ROS2.md")
YAML = os.path.join(
    ROOT, "gazebo-dynamic", "ros2", "config", "ros_gz_bridge.yaml")
PATH_SUFFIXES = (".md", ".py", ".yaml", ".yml", ".json", ".sh", ".cc",
                 ".xacro", ".urdf", ".sdf", "/")


def documented_paths(text):
    paths = set(re.findall(r"\]\(([^)]+)\)", text))
    for token in re.findall(r"`([^`]+)`", text):
        if " " not in token and token.endswith(PATH_SUFFIXES):
            paths.add(token)
    return {p for p in paths if not p.startswith(("http://", "https://"))}


def path_exists(rel):
    candidates = [
        os.path.join(ROOT, "gazebo-dynamic", rel),          # doc dir
        os.path.join(ROOT, rel),                            # repo root
        os.path.join(ROOT, "gazebo-dynamic", "ros2", rel),  # ros2 subdir ctx
    ]
    return any(os.path.exists(os.path.normpath(c)) for c in candidates)


class TestRos2DocContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(DOC, encoding="utf-8") as f:
            cls.doc = f.read()
        with open(YAML, encoding="utf-8") as f:
            cls.yaml = f.read()

    def test_every_documented_path_exists(self):
        missing = [p for p in sorted(documented_paths(self.doc))
                   if not path_exists(p)]
        self.assertEqual(missing, [])

    def test_documented_delta_topics_match_bridge_yaml(self):
        yaml_topics = set(re.findall(
            r'ros_topic_name:\s*"([^"]+)"', self.yaml))
        self.assertIn("/delta/joint_cmd", yaml_topics)
        documented = set(re.findall(r"/delta/[a-z0-9_/]+", self.doc))
        self.assertTrue(documented <= yaml_topics,
                        f"doc topics not in bridge yaml: "
                        f"{documented - yaml_topics}")

    def test_no_runtime_claim_wording_preserved(self):
        # Arabic doc: integration "not yet proven", seed gate not run,
        # hardware interface still TODO. Guard against silent upgrades.
        for phrase in ("لم يُثبت بعد", "seed 7+42", "TODO"):
            self.assertIn(phrase, self.doc)


if __name__ == "__main__":
    unittest.main()
