"""Unit tests for scripts/preflight.py (#210). Stdlib only, no Gazebo."""
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import preflight as pf  # noqa: E402


class TestClassifyColour(unittest.TestCase):
    def test_yellow_black_white(self):
        self.assertEqual(pf.classify_colour([0.95, 0.75, 0.1]), "yellow")
        self.assertEqual(pf.classify_colour([0.05, 0.05, 0.05]), "black")
        self.assertEqual(pf.classify_colour([0.9, 0.92, 0.88]), "white")

    def test_boundaries(self):
        # Yellow needs r>0.8, g>0.5, b<0.3, r>b+0.4 (all strict).
        self.assertEqual(pf.classify_colour([0.8, 0.75, 0.1]), "other")
        self.assertEqual(pf.classify_colour([0.95, 0.5, 0.1]), "other")
        self.assertEqual(pf.classify_colour([0.95, 0.75, 0.3]), "other")
        # Black is max<=0.25 inclusive; white min>=0.75, spread<=0.1.
        self.assertEqual(pf.classify_colour([0.25, 0.2, 0.1]), "black")
        self.assertEqual(pf.classify_colour([0.26, 0.2, 0.1]), "other")
        self.assertEqual(pf.classify_colour([0.75, 0.85, 0.8]), "white")
        self.assertEqual(pf.classify_colour([0.74, 0.85, 0.8]), "other")
        self.assertEqual(pf.classify_colour([0.75, 0.86, 0.8]), "other")

    def test_short_and_rgba(self):
        self.assertEqual(pf.classify_colour([]), "other")
        self.assertEqual(pf.classify_colour([0.95, 0.75]), "other")
        self.assertEqual(pf.classify_colour([0.95, 0.75, 0.1, 1.0]), "yellow")


def make_root(base: Path) -> Path:
    root = base / "gazebo-dynamic"
    (root / "scripts").mkdir(parents=True)
    (root / "scripts" / "main.py").write_text("x\n")
    (root / "run.sh").write_text("#!/bin/sh\n")
    return root


class TestFindRoot(unittest.TestCase):
    def test_explicit_root_and_parent(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            self.assertEqual(pf.find_root(str(root)), root.resolve())
            self.assertEqual(pf.find_root(str(Path(td))), root.resolve())

    def test_missing_returns_none(self):
        with tempfile.TemporaryDirectory() as td:
            self.assertIsNone(pf.find_root(td))
            self.assertIsNone(pf.find_root(str(Path(td) / "nope")))


class TestCheckFiles(unittest.TestCase):
    def test_missing_inputs_reported(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            checks = pf.check_files(root, allow_unbuilt=False)
            by_name = {c.name: c for c in checks}
            self.assertEqual(by_name["scripts/main.py"].status, pf.PASS)
            self.assertEqual(by_name["README.md"].status, pf.FAIL)
            self.assertEqual(by_name["README.md"].detail, "missing")
            self.assertEqual(
                by_name["plugin/libDeltaControl.so"].status, pf.FAIL)
            self.assertEqual(by_name["results/"].status, pf.WARN)

    def test_allow_unbuilt_warns(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            checks = pf.check_files(root, allow_unbuilt=True)
            plugin = [c for c in checks
                      if c.name == "plugin/libDeltaControl.so"][0]
            self.assertEqual(plugin.status, pf.WARN)

    def test_empty_file_fails_and_built_plugin_passes(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            (root / "README.md").write_text("")
            (root / "plugin").mkdir()
            (root / "plugin" / "libDeltaControl.so").write_bytes(b"\x7fELF")
            (root / "results").mkdir()
            checks = pf.check_files(root, allow_unbuilt=False)
            by_name = {c.name: c for c in checks}
            self.assertEqual(by_name["README.md"].status, pf.FAIL)
            self.assertEqual(by_name["README.md"].detail, "file is empty")
            self.assertEqual(
                by_name["plugin/libDeltaControl.so"].status, pf.PASS)
            self.assertNotIn("results/", by_name)


class TestRenderText(unittest.TestCase):
    def checks(self, *statuses):
        return [pf.Check("g", f"c{i}", s) for i, s in enumerate(statuses)]

    def test_pass_warn_strict_semantics(self):
        root = Path("/tmp/x")
        self.assertIn("OVERALL: PASS",
                      pf.render_text(root, self.checks(pf.PASS), False))
        self.assertIn("OVERALL: PASS",
                      pf.render_text(root, self.checks(pf.WARN), False))
        self.assertIn("OVERALL: FAIL",
                      pf.render_text(root, self.checks(pf.WARN), True))
        self.assertIn("OVERALL: FAIL",
                      pf.render_text(root, self.checks(pf.FAIL), False))

    def test_summary_counts(self):
        text = pf.render_text(Path("/tmp/x"),
                              self.checks(pf.PASS, pf.WARN, pf.FAIL), False)
        self.assertIn("Summary: 1 pass, 1 warn, 1 fail", text)


if __name__ == "__main__":
    unittest.main()
