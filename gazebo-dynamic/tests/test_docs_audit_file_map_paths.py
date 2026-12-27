"""DOCS_AUDIT.md vs FILE_MAP.md referenced paths parity (#1051)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
AUDIT_PATHS = {
    "./plugin/build.sh", "./run.sh", "gazebo-dynamic/",
    "gazebo-dynamic/README.md", "gazebo-dynamic/plugin/build.sh",
    "gazebo-dynamic/run.sh", "plugin/build.sh", "plugin/libDeltaControl.so",
    "results/control_log.csv", "results/delta_gazebo.mp4",
    "results/delta_gazebo_h264.mp4", "results/run_result.json",
    "scripts/gen_world.py", "scripts/main.py",
}
SHARED_CORE = {"plugin/build.sh", "scripts/gen_world.py", "scripts/main.py"}


def audit_paths(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and ":" not in t and "*" not in t
            and not t.strip().startswith(("http", "/", "$"))}


def errors(audit, file_map):
    errs = []
    if audit_paths(audit) != AUDIT_PATHS:
        errs.append(f"DOCS_AUDIT paths drifted: {sorted(audit_paths(audit))}")
    for core in SHARED_CORE:
        if core not in file_map:
            errs.append(f"FILE_MAP no longer references shared core {core}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.a = (GD / "DOCS_AUDIT.md").read_text()
        self.f = (GD / "FILE_MAP.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.a, self.f), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.a.replace("scripts/main.py", "scripts/main2.py"), self.f))


if __name__ == "__main__":
    unittest.main()
