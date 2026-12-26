#!/usr/bin/env python3
"""Unit tests for preflight.py (Issue #210). Stdlib unittest only.

Covers classify_colour boundaries, find_root, check_files on a temp
tree (missing inputs reported, allow_unbuilt behaviour) and
render_text strict/non-strict overall semantics. No Gazebo run and
no simulation numbers are claimed.
"""

import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import preflight  # noqa: E402


def by_name(checks):
    return {c.name: c for c in checks}


class ClassifyColourTests(unittest.TestCase):
    def test_yellow(self):
        self.assertEqual(preflight.classify_colour((1.0, 0.85, 0.0)), "yellow")
        self.assertEqual(preflight.classify_colour((0.81, 0.51, 0.29)), "yellow")

    def test_yellow_boundaries_are_exclusive(self):
        # r must be > 0.8, g > 0.5, b < 0.3 and r > b + 0.4.
        self.assertEqual(preflight.classify_colour((0.8, 0.85, 0.0)), "other")
        self.assertEqual(preflight.classify_colour((1.0, 0.5, 0.0)), "other")
        self.assertEqual(preflight.classify_colour((1.0, 0.85, 0.3)), "other")
        self.assertEqual(preflight.classify_colour((0.85, 0.6, 0.45)), "other")

    def test_black_boundary_is_inclusive(self):
        self.assertEqual(preflight.classify_colour((0.0, 0.0, 0.0)), "black")
        self.assertEqual(
            preflight.classify_colour((0.25, 0.25, 0.25)), "black")
        self.assertEqual(
            preflight.classify_colour((0.26, 0.0, 0.0)), "other")

    def test_white_boundaries_are_inclusive(self):
        self.assertEqual(preflight.classify_colour((1.0, 1.0, 1.0)), "white")
        self.assertEqual(
            preflight.classify_colour((0.75, 0.85, 0.75)), "white")
        # Spread above 0.1 or a channel below 0.75 is not white.
        self.assertEqual(
            preflight.classify_colour((0.75, 0.86, 0.75)), "other")
        self.assertEqual(
            preflight.classify_colour((0.74, 0.74, 0.74)), "other")

    def test_short_and_extra_channels(self):
        self.assertEqual(preflight.classify_colour(()), "other")
        self.assertEqual(preflight.classify_colour((1.0, 0.85)), "other")
        # A fourth (alpha) channel is ignored.
        self.assertEqual(
            preflight.classify_colour((1.0, 0.85, 0.0, 1.0)), "yellow")
        self.assertEqual(preflight.classify_colour((0.5, 0.2, 0.9)), "other")


class FindRootTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def make_root(self, root):
        (root / "scripts").mkdir(parents=True)
        (root / "scripts" / "main.py").write_text("# main\n")
        (root / "run.sh").write_text("#!/bin/sh\n")
        return root

    def test_explicit_root(self):
        root = self.make_root(self.base / "gazebo-dynamic")
        self.assertEqual(
            preflight.find_root(str(root)), root.resolve())

    def test_repo_root_containing_gazebo_dynamic(self):
        root = self.make_root(self.base / "gazebo-dynamic")
        self.assertEqual(
            preflight.find_root(str(self.base)), root.resolve())

    def test_missing_markers_returns_none(self):
        self.assertIsNone(preflight.find_root(str(self.base)))
        # run.sh alone (no scripts/main.py) is not a root.
        (self.base / "run.sh").write_text("#!/bin/sh\n")
        self.assertIsNone(preflight.find_root(str(self.base)))
        # scripts/main.py alone (no run.sh) is not a root either.
        (self.base / "run.sh").unlink()
        (self.base / "scripts").mkdir()
        (self.base / "scripts" / "main.py").write_text("# main\n")
        self.assertIsNone(preflight.find_root(str(self.base)))

    def test_default_root_is_this_checkout(self):
        # With no --root, the script-relative candidate is this repo's
        # gazebo-dynamic root, which carries both marker files.
        root = preflight.find_root(None)
        self.assertIsNotNone(root)
        self.assertTrue((root / "scripts" / "main.py").is_file())
        self.assertTrue((root / "run.sh").is_file())


class CheckFilesTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, rel, text="x\n", executable=False):
        path = self.root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        if executable:
            path.chmod(path.stat().st_mode | stat.S_IXUSR)
        return path

    def write_all_required(self):
        for rel in preflight.REQUIRED_FILES:
            self.write(rel, executable=rel.endswith(".sh"))

    def test_missing_inputs_are_reported_not_skipped(self):
        checks = by_name(preflight.check_files(self.root, False))
        for rel in preflight.REQUIRED_FILES:
            self.assertIn(rel, checks)
            self.assertEqual(checks[rel].status, preflight.FAIL)
            self.assertEqual(checks[rel].detail, "missing")
        self.assertEqual(
            checks["plugin/libDeltaControl.so"].status, preflight.FAIL)
        self.assertEqual(checks["results/"].status, preflight.WARN)

    def test_allow_unbuilt_downgrades_plugin_to_warn(self):
        strict = by_name(preflight.check_files(self.root, False))
        lenient = by_name(preflight.check_files(self.root, True))
        self.assertEqual(
            strict["plugin/libDeltaControl.so"].status, preflight.FAIL)
        self.assertEqual(
            lenient["plugin/libDeltaControl.so"].status, preflight.WARN)
        # allow_unbuilt changes nothing else.
        for name, check in strict.items():
            if name != "plugin/libDeltaControl.so":
                self.assertEqual(lenient[name].status, check.status, name)

    def test_complete_tree_passes(self):
        self.write_all_required()
        self.write("plugin/libDeltaControl.so", "ELF")
        (self.root / "results").mkdir()
        checks = preflight.check_files(self.root, False)
        self.assertTrue(checks)
        self.assertTrue(
            all(c.status == preflight.PASS for c in checks),
            [(c.name, c.status, c.detail) for c in checks])

    def test_empty_required_file_fails(self):
        self.write_all_required()
        self.write("scripts/main.py", "")
        checks = by_name(preflight.check_files(self.root, True))
        self.assertEqual(checks["scripts/main.py"].status, preflight.FAIL)
        self.assertEqual(checks["scripts/main.py"].detail, "file is empty")

    def test_non_executable_script_warns(self):
        self.write_all_required()
        run_sh = self.root / "run.sh"
        run_sh.chmod(run_sh.stat().st_mode & ~0o111)
        if os.access(run_sh, os.X_OK):
            self.skipTest("filesystem ignores executable bits")
        checks = by_name(preflight.check_files(self.root, True))
        self.assertEqual(
            checks["run.sh executable"].status, preflight.WARN)


class RenderTextTests(unittest.TestCase):
    def render(self, checks, strict):
        return preflight.render_text(Path("/tmp/root"), checks, strict)

    def test_all_pass(self):
        checks = [preflight.Check("files", "a", preflight.PASS)]
        for strict in (False, True):
            text = self.render(checks, strict)
            self.assertIn("Summary: 1 pass, 0 warn, 0 fail", text)
            self.assertIn("OVERALL: PASS", text)

    def test_warn_passes_non_strict_and_fails_strict(self):
        checks = [
            preflight.Check("files", "a", preflight.PASS),
            preflight.Check("files", "b", preflight.WARN, "meh", "fix it"),
        ]
        text = self.render(checks, False)
        self.assertIn("Summary: 1 pass, 1 warn, 0 fail", text)
        self.assertIn("OVERALL: PASS", text)
        self.assertIn("hint: fix it", text)
        strict_text = self.render(checks, True)
        self.assertIn("OVERALL: FAIL", strict_text)

    def test_fail_fails_in_both_modes(self):
        checks = [preflight.Check("files", "a", preflight.FAIL, "missing")]
        for strict in (False, True):
            text = self.render(checks, strict)
            self.assertIn("Summary: 0 pass, 0 warn, 1 fail", text)
            self.assertIn("OVERALL: FAIL", text)
            self.assertIn("missing", text)

    def test_groups_and_no_simulation_claim(self):
        checks = [
            preflight.Check("files", "a", preflight.PASS),
            preflight.Check("tools", "gz", preflight.PASS, "/usr/bin/gz"),
        ]
        text = self.render(checks, False)
        self.assertIn("(simulation not run)", text)
        self.assertIn("[files]", text)
        self.assertIn("[tools]", text)


if __name__ == "__main__":
    unittest.main()
