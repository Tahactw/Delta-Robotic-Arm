"""DOCS_AUDIT.md referenced paths existence parity (#1260)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {'gazebo-dynamic/run.sh', 'results/run_result.json', 'results/delta_gazebo.mp4', 'scripts/main.py', './plugin/build.sh', 'gazebo-dynamic/', 'scripts/gen_world.py', 'results/control_log.csv', './run.sh', '/tmp/delta_gz_plugins', 'plugin/build.sh', '/tmp/gzdev', 'plugin/libDeltaControl.so', 'results/delta_gazebo_h264.mp4', 'gazebo-dynamic/plugin/build.sh', 'gazebo-dynamic/README.md'}
EXISTING_GD = {'plugin/build.sh', 'scripts/main.py', 'scripts/gen_world.py', 'results/run_result.json', 'results/control_log.csv'}


def referenced(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and "\n" not in t
            and ":" not in t and "*" not in t}


def errors(text, exists_gd):
    errs = []
    if referenced(text) != REFERENCED:
        errs.append(f"referenced paths drifted: {sorted(referenced(text))}")
    for rel in EXISTING_GD:
        if not exists_gd(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/gen_world.py", "scripts/gen_world2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
