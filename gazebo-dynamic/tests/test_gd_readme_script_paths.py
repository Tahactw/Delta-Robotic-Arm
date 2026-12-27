"""gazebo-dynamic/README.md referenced script paths (#1168)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPTS = {"scripts/make_assets.py", "scripts/scenario.py",
           "scripts/sweep.py", "scripts/vision.py"}


def errors(text, exists):
    errs = []
    found = set(re.findall(r"scripts/[a-z_]+\.py", text))
    if found != SCRIPTS:
        errs.append(f"README script paths drifted: {sorted(found)}")
    for rel in SCRIPTS:
        if not exists(rel):
            errs.append(f"referenced script missing: gazebo-dynamic/{rel}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/sweep.py", "scripts/sweep2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
