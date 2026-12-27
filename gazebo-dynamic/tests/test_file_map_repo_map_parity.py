"""FILE_MAP.md vs REPO_MAP.md path-set parity/divergence pin (#908).

FILE_MAP paths are relative to gazebo-dynamic/ and mostly un-backticked;
they are normalised with that prefix. REPO_MAP paths are backticked and
repo-relative. Current divergence is pinned, not harmonised.
"""
import hashlib
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OVERLAP = {
    "gazebo-dynamic/scripts/analyze_results.py",
    "gazebo-dynamic/scripts/gen_world.py",
    "gazebo-dynamic/scripts/kinematics.py",
    "gazebo-dynamic/scripts/main.py",
    "gazebo-dynamic/scripts/metrics_report.py",
    "gazebo-dynamic/scripts/validate_world.py",
    "gazebo-dynamic/tests/test_kinematics.py",
}
FILE_ONLY = {
    "gazebo-dynamic/plugin/DeltaControl.cc",
    "gazebo-dynamic/plugin/build.sh",
    "gazebo-dynamic/plugin/libDeltaControl.so",
    "gazebo-dynamic/results/control_log.csv",
    "gazebo-dynamic/results/control_log_seed42.csv",
    "gazebo-dynamic/results/control_log_seed7.csv",
    "gazebo-dynamic/results/delta_gazebo.mp4",
    "gazebo-dynamic/results/delta_gazebo_h264.mp4",
    "gazebo-dynamic/results/delta_gazebo_seed7.mp4",
    "gazebo-dynamic/results/final_frame.png",
    "gazebo-dynamic/results/run_result.json",
    "gazebo-dynamic/results/run_result_seed42.json",
    "gazebo-dynamic/results/run_result_seed7.json",
    "gazebo-dynamic/worlds/pickplace.sdf",
}
# REPO_MAP-only set pinned by count + digest (119 entries; update deliberately).
REPO_ONLY_COUNT = 119
REPO_ONLY_SHA256 = "9898a752feb5c8d46b7ffc72a75a7d73f81dd68ba139f8d06f68aacf91aaffe2"
EXT = re.compile(r"\.[A-Za-z0-9]+$")


def file_map_paths(text):
    toks = set(re.findall(r"(?<![\w/.-])((?:[A-Za-z0-9_.-]+/)+[A-Za-z0-9_.-]+)", text))
    return {"gazebo-dynamic/" + t for t in toks
            if EXT.search(t) and not t.startswith("gazebo-dynamic/")}


def repo_map_paths(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and ":" not in t and "*" not in t
            and not t.strip().startswith(("http", "/", "$"))}


def errors(file_text, repo_text, exists):
    errs = []
    a, b = file_map_paths(file_text), repo_map_paths(repo_text)
    if a & b != OVERLAP:
        errs.append(f"overlap drifted: {sorted(a & b)}")
    if a - b != FILE_ONLY:
        errs.append(f"FILE_MAP-only drifted: {sorted(a - b)}")
    repo_only = b - a
    digest = hashlib.sha256("\n".join(sorted(repo_only)).encode()).hexdigest()
    if len(repo_only) != REPO_ONLY_COUNT or digest != REPO_ONLY_SHA256:
        errs.append("REPO_MAP-only set drifted (count/digest)")
    for p in sorted(a & b):
        if not exists(p):
            errs.append(f"shared path missing on disk: {p}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.f = (ROOT / "gazebo-dynamic/FILE_MAP.md").read_text()
        self.r = (ROOT / "REPO_MAP.md").read_text()

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.f, self.r, lambda p: (ROOT / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.f.replace("scripts/main.py", "scripts/main2.py"),
                               self.r, lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
