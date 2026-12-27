"""VISUALS.md referenced-path existence recompute (#982).

Paths in VISUALS.md are relative to gazebo-dynamic/ unless noted.
Existing paths and generated/output paths are pinned separately;
generated outputs must not silently become required tracked files.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
EXISTING = [
    "scripts/gen_world.py", "scripts/main.py", "scripts/make_assets.py",
    "run.sh",
]
EXISTING_ROOT = ["models/DeltaFixed"]
GENERATED = [
    "results/delta_gazebo.mp4", "results/assets/",
    "contact_sheet_1fps.png", "run_result.json", "control_log.csv",
]
PINS = ["/closeup_cam", "640x480", "1.40 N·m", "Delta Robot"]


def errors(text, exists_gd, exists_root):
    errs = []
    for pin in PINS:
        if pin not in text:
            errs.append(f"VISUALS.md pin missing: {pin}")
    for rel in EXISTING:
        if rel not in text and f"./{rel}" not in text:
            errs.append(f"VISUALS.md no longer references {rel}")
        if not exists_gd(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    for rel in EXISTING_ROOT:
        if rel not in text:
            errs.append(f"VISUALS.md no longer references {rel}")
        if not exists_root(rel):
            errs.append(f"referenced root path missing: {rel}")
    for rel in GENERATED:
        if rel not in text:
            errs.append(f"VISUALS.md generated-output reference drifted: {rel}")
    return errs


class VisualsPaths(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "VISUALS.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text,
                                lambda p: (GD / p).exists(),
                                lambda p: (ROOT / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/gen_world.py", "scripts/gen2.py"),
                               lambda p: (GD / p).exists(),
                               lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
