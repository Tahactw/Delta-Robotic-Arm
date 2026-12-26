"""Tests for ros2/check_constants.py (Issue #160). Stdlib only."""
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "ros2"))
import check_constants as cc  # noqa: E402

FILES = ["SPEC.md", "gazebo-dynamic/scripts/kinematics.py",
         "ros2/delta_description/urdf/delta.urdf.xacro",
         "ros2/delta_description/config/controllers.yaml"]


class TestConstantsChecker(unittest.TestCase):
    def test_passes_on_main(self):
        self.assertEqual(cc.check(ROOT), [])

    def _drifted(self, rel, old, new):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp)
        for rel_path in FILES:
            dest = tmp / rel_path
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ROOT / rel_path, dest)
        target = tmp / rel
        text = target.read_text()
        self.assertIn(old, text)
        target.write_text(text.replace(old, new, 1))
        return cc.check(tmp)

    def test_urdf_geometry_drift_fails(self):
        problems = self._drifted(
            "ros2/delta_description/urdf/delta.urdf.xacro",
            'name="L2" value="0.3157"', 'name="L2" value="0.3200"')
        self.assertTrue(any("L2" in p for p in problems), problems)

    def test_kinematics_drift_fails(self):
        problems = self._drifted(
            "gazebo-dynamic/scripts/kinematics.py",
            "0.07465", "0.07500")
        self.assertTrue(any("Rb" in p for p in problems), problems)

    def test_cap_drift_fails(self):
        problems = self._drifted(
            "ros2/delta_description/urdf/delta.urdf.xacro",
            'effort="1.40"', 'effort="2.00"')
        self.assertTrue(any("cap" in p for p in problems), problems)

    def test_spec_drift_fails(self):
        problems = self._drifted("SPEC.md", "Rp 34.7 mm", "Rp 35.0 mm")
        self.assertTrue(any("Rp" in p for p in problems), problems)


if __name__ == "__main__":
    unittest.main()
