"""Tests for scripts/validate_world.py (Issue #229). Stdlib, temp SDF."""
import importlib.util
import contextlib
import io
import os
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = os.path.join(os.path.dirname(__file__), "..")
spec = importlib.util.spec_from_file_location(
    "validate_world", os.path.join(ROOT, "scripts", "validate_world.py"))
vw = importlib.util.module_from_spec(spec)
sys.modules["validate_world"] = vw  # dataclasses resolve via sys.modules
spec.loader.exec_module(vw)

SDF = """<?xml version="1.0"?>
<sdf version="1.10">
  <world name="test_world">
    <model name="arm">
      <link name="base">
        <visual name="v"><geometry><mesh>
          <uri>{uri}</uri>
        </mesh></geometry></visual>
      </link>
      <link name="tip"/>
      <joint name="j0" type="revolute">
        <parent>base</parent><child>tip</child>
      </joint>
    </model>
  </world>
</sdf>
"""


class TestValidateWorld(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def write_sdf(self, uri, name="world.sdf"):
        path = self.dir / name
        path.write_text(SDF.format(uri=uri))
        return path

    def test_discover_inputs_file_dir_glob_dedupe(self):
        a = self.write_sdf("mesh.stl", "a.sdf")
        self.write_sdf("mesh.stl", "b.sdf")
        (self.dir / "note.txt").write_text("x")
        self.assertEqual(vw.discover_inputs([str(a)]), [a.resolve()])
        found = vw.discover_inputs([str(self.dir)])
        self.assertEqual([p.name for p in found], ["a.sdf", "b.sdf"])
        globbed = vw.discover_inputs([str(self.dir / "*.sdf"), str(a)])
        self.assertEqual(len(globbed), 2)  # duplicate a.sdf deduped

    def test_element_path(self):
        root = ET.fromstring(SDF.format(uri="mesh.stl"))
        parents = {id(c): p for p in root.iter() for c in list(p)}
        joint = root.find(".//joint")
        self.assertEqual(
            vw.element_path(joint, parents),
            "sdf/world[test_world]/model[arm]/joint[j0]")

    def test_validate_resolves_local_mesh(self):
        (self.dir / "mesh.stl").write_bytes(b"solid x\nendsolid x\n")
        report = vw.validate_file(self.write_sdf("mesh.stl"), [], [], False)
        self.assertTrue(report.valid, report.errors)
        self.assertEqual(report.references[0].status, "resolved")
        self.assertTrue(
            report.references[0].resolved_path.endswith("mesh.stl"))

    def test_validate_reports_missing_reference(self):
        report = vw.validate_file(
            self.write_sdf("no_such_mesh.stl"), [], [], False)
        self.assertFalse(report.valid)
        self.assertEqual(report.references[0].status, "missing")
        self.assertTrue(any("missing file reference" in e
                            for e in report.errors), report.errors)

    def test_render_text_and_main_exit_semantics(self):
        (self.dir / "mesh.stl").write_bytes(b"solid x\nendsolid x\n")
        good = self.write_sdf("mesh.stl", "good.sdf")
        bad = self.write_sdf("gone.stl", "bad.sdf")
        text = vw.render_text(
            [vw.validate_file(good, [], [], False),
             vw.validate_file(bad, [], [], False)])
        self.assertIn("OK:", text)
        self.assertIn("INVALID:", text)
        self.assertIn("Overall: 1/2 file(s) valid", text)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(vw.main([str(good)]), 0)
            self.assertEqual(vw.main([str(bad)]), 1)
            self.assertEqual(
                vw.main([str(self.dir / "nope_*.sdf")]), 1)


if __name__ == "__main__":
    unittest.main()
