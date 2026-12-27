"""README.md referenced paths vs REPO_MAP.md inventory (#939). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
README_ONLY = {
    "gazebo-dynamic/plugin/build.sh",
    "models/Delta/Delta.sdf",
    "models/DeltaFixed/model.sdf",
    "pickplace/models/",
}
OVERLAP = {
    "cad/Delta_X_1_-_v2.STEP", "gazebo-dynamic/", "gazebo-dynamic/README.md",
    "gazebo-dynamic/run.sh", "models/", "pickplace/",
    "scripts/delta_kinematics.py", "scripts/extract_step_meshes.py",
    "scripts/generate_model.py",
}


def paths(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and ":" not in t and "*" not in t
            and not t.strip().startswith(("http", "/", "$"))}


def errors(readme, repo_map, exists):
    errs = []
    a, b = paths(readme), paths(repo_map)
    if a & b != OVERLAP:
        errs.append(f"overlap drifted: {sorted(a & b)}")
    if a - b != README_ONLY:
        errs.append(f"README-only divergence drifted: {sorted(a - b)}")
    for p in sorted(a):
        if not exists(p):
            errs.append(f"README path missing on disk: {p}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.r = (ROOT / "README.md").read_text()
        self.m = (ROOT / "REPO_MAP.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.r, self.m, lambda p: (ROOT / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.r.replace("gazebo-dynamic/run.sh", "gazebo-dynamic/run2.sh"),
                               self.m, lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
