"""KINEMATICS_NOTES.md referenced paths existence parity (#1200)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {'scripts/delta_kinematics.py', 'gazebo-dynamic/README.md', 'gazebo-dynamic/scripts/kinematics.py'}
EXISTING_GD = set()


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
        self.text = (GD / "KINEMATICS_NOTES.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/delta_kinematics.py", "scripts/delta_kinematics2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
