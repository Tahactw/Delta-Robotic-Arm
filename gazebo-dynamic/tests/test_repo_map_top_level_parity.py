"""REPO_MAP.md top-level inventory vs repository tree (#1083).

Divergence pinned: REPO_MAP (refreshed 2026-12-26) omits tests/,
which now exists at top level.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAP_DIRS = {".github", "cad", "gazebo-dynamic", "models", "octave-pid-a",
            "octave-pid-b", "pickplace", "ros2", "scripts", "worlds"}


def map_dirs(text):
    section = text.split("## Top-level areas", 1)[1].split("##", 1)[0]
    return {m.rstrip("/") for m in re.findall(r"- `([^`]+/)`", section)}


def errors(text, tree_dirs):
    errs = []
    if map_dirs(text) != MAP_DIRS:
        errs.append(f"REPO_MAP top-level dirs drifted: {sorted(map_dirs(text))}")
    if tree_dirs - MAP_DIRS != {"tests"}:
        errs.append(f"tree-only top-level dirs drifted: {sorted(tree_dirs - MAP_DIRS)}")
    if not MAP_DIRS <= tree_dirs:
        errs.append("REPO_MAP lists a top-level dir missing from tree")
    return errs


class Parity(unittest.TestCase):
    def test_divergence_pinned(self):
        text = (ROOT / "REPO_MAP.md").read_text()
        tree = {p.name for p in ROOT.iterdir() if p.is_dir() and p.name != ".git"}
        self.assertEqual(errors(text, tree), [])

    def test_mutation_fails(self):
        text = (ROOT / "REPO_MAP.md").read_text()
        self.assertTrue(errors(text.replace("- `cad/`", "- `cad2/`"), MAP_DIRS | {"tests"}))


if __name__ == "__main__":
    unittest.main()
