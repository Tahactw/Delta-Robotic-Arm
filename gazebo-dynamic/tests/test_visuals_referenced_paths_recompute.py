"""VISUALS.md referenced paths existence recompute (#1126).

Recomputes every backticked slash-path in VISUALS.md and pins the
existing vs generated/output classification exactly.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {
    "/closeup_cam", "models/DeltaFixed",
    "scripts/gen_world.py", "scripts/main.py", "scripts/make_assets.py",
}
EXISTING_GD = {"scripts/gen_world.py", "scripts/main.py", "scripts/make_assets.py"}


def referenced(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and "\n" not in t}


def errors(text, exists_gd, exists_root):
    errs = []
    if referenced(text) != REFERENCED:
        errs.append(f"VISUALS referenced paths drifted: {sorted(referenced(text))}")
    for rel in EXISTING_GD:
        if not exists_gd(rel):
            errs.append(f"missing gazebo-dynamic/{rel}")
    if not exists_root("models/DeltaFixed"):
        errs.append("missing models/DeltaFixed")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "VISUALS.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists(),
                                lambda p: (ROOT / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/main.py", "scripts/main2.py"),
                               lambda p: (GD / p).exists(),
                               lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
