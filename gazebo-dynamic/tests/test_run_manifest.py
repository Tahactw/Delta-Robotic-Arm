"""Unit tests for scripts/run_manifest.py (#211). Stdlib only, no sim run."""
import hashlib
import json
import os
import re
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import run_manifest as rm  # noqa: E402


def make_root(base: Path) -> Path:
    root = base / "gazebo-dynamic"
    (root / "worlds").mkdir(parents=True)
    (root / "plugin").mkdir()
    (root / "scripts").mkdir()
    (root / "run.sh").write_text("SEED=${SEED:-7}\n")
    (root / "worlds" / "pickplace.sdf").write_text(
        '<sdf version="1.10"><world name="pickplace">'
        '<plugin filename="DeltaControl" name="DeltaControl"/>'
        "</world></sdf>\n")
    (root / "plugin" / "DeltaControl.cc").write_text("// plugin\n")
    (root / "plugin" / "build.sh").write_text(
        "g++ -std=c++17 $(pkg-config --cflags gz-sim8 gz-transport13)\n")
    (root / "scripts" / "main.py").write_text('VERSION = "1.2"\n')
    return root


def build(root):
    return rm.build_manifest(root, {}, import_scenario=False)


class TestDeterminism(unittest.TestCase):
    def test_byte_identical_on_unchanged_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            self.assertEqual(rm.render(build(root)), rm.render(build(root)))

    def test_manifest_sha256_self_consistent(self):
        with tempfile.TemporaryDirectory() as td:
            manifest = build(make_root(Path(td)))
            digest = manifest.pop("manifest_sha256")
            canonical = json.dumps(manifest, sort_keys=True,
                                   separators=(",", ":")).encode()
            self.assertEqual(digest, hashlib.sha256(canonical).hexdigest())

    def test_no_timestamps(self):
        with tempfile.TemporaryDirectory() as td:
            text = rm.render(build(make_root(Path(td))))
            self.assertNotRegex(text, r"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}")
            self.assertNotIn("timestamp", text.lower())
            self.assertNotIn("generated_at", text.lower())

    def test_file_hashes_and_versions(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            manifest = build(root)
            by_path = {f["path"]: f for f in manifest["files"]}
            expect = hashlib.sha256(b"SEED=${SEED:-7}\n").hexdigest()
            self.assertEqual(by_path["run.sh"]["sha256"], expect)
            self.assertEqual(manifest["versions"]["world"]["sdf_version"],
                             "1.10")
            self.assertEqual(
                manifest["versions"]["scripts"]["scripts/main.py"], "1.2")
            self.assertIn("gz-sim8",
                          manifest["versions"]["plugin"]["build_packages"])


class TestMissingInputs(unittest.TestCase):
    def test_missing_fixed_inputs_listed(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            (root / "plugin" / "build.sh").unlink()
            (root / "worlds" / "pickplace.sdf").unlink()
            manifest = build(root)
            self.assertIn("plugin/build.sh", manifest["missing_inputs"])
            self.assertIn("worlds/pickplace.sdf",
                          manifest["missing_inputs"])
            paths = [f["path"] for f in manifest["files"]]
            self.assertNotIn("plugin/build.sh", paths)


class TestCheckMode(unittest.TestCase):
    def test_check_exit_codes(self):
        with tempfile.TemporaryDirectory() as td:
            root = make_root(Path(td))
            saved = Path(td) / "manifest.json"
            saved.write_text(rm.render(build(root)))
            argv = ["--root", str(root), "--no-import-scenario",
                    "--check", str(saved)]
            self.assertEqual(rm.main(argv), 0)
            (root / "run.sh").write_text("SEED=${SEED:-42}\n")
            self.assertEqual(rm.main(argv), 1)


if __name__ == "__main__":
    unittest.main()
