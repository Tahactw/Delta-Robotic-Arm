"""Fixture tests for config_check parsers (#212). Agent 2."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import config_check as cc

RUN_SH = "SEED=${SEED:-7}\nBELT=${BELT:-0.1}\n"
README = ("seed 7, 6 cubes, belt 100 mm/s\nValidated on seeds 7 and 42\n"
          "hard limit 1.40 N·m\nSuction is sealed (8 N cap)\n")
RUNBOOK = "SEED=7, CUBES=6, BELT=0.1\nseeds 7 / 42\n"
WORLD = """<sdf><world><plugin name="TrackController">
<min_velocity>-0.2</min_velocity><max_velocity>0.2</max_velocity></plugin>
<joint><effort>1.4</effort></joint><joint><effort>1.4</effort></joint>
<suction_cap>8</suction_cap><seed>7</seed></world></sdf>"""


class Parsers(unittest.TestCase):
    def test_parse_run_sh(self):
        self.assertEqual(cc.parse_run_sh(RUN_SH), (7, 0.1))

    def test_parse_readme(self):
        d = cc.parse_readme(README)
        self.assertEqual(d["belt_mps"], 0.1)
        self.assertEqual(d["seeds"], {7, 42})
        self.assertEqual(d["torque_nm"], 1.40)
        self.assertEqual(d["suction_n"], 8.0)

    def test_parse_runbook(self):
        d = cc.parse_runbook(RUNBOOK)
        self.assertEqual((d["seed"], d["belt_mps"], d["seeds"]), (7, 0.1, {7, 42}))

    def test_parse_world(self):
        d = cc.parse_world(WORLD)
        self.assertEqual(d["efforts"], [1.4, 1.4])
        self.assertEqual(d["suction_caps"], [8.0])
        self.assertEqual(d["track_bounds"], (-0.2, 0.2))
        self.assertEqual(d["seeds"], [7.0])

    def test_parse_errors(self):
        for fn in (cc.parse_run_sh, cc.parse_readme, cc.parse_runbook):
            with self.assertRaises(cc.ParseError):
                fn("nothing canonical here")
        with self.assertRaises(cc.ParseError):
            cc.parse_world("<sdf><effort>nan</effort></sdf>")

    def test_close_tolerance_boundaries(self):
        self.assertTrue(cc.close(1.40, 1.40))
        self.assertTrue(cc.close(0.0, cc.TOL))
        self.assertTrue(cc.close(1.40, 1.40 + cc.TOL / 2))
        self.assertFalse(cc.close(0.0, 2 * cc.TOL))
        self.assertFalse(cc.close(1.40, 1.41))

    def _report(self, world):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / "run.sh").write_text(RUN_SH)
            (root / "README.md").write_text(README)
            (root / "RUNBOOK.md").write_text(RUNBOOK)
            (root / "worlds").mkdir()
            (root / "worlds" / "pickplace.sdf").write_text(world)
            return cc.run_checks(root, {})

    def test_consistent_fixture_passes(self):
        self.assertEqual(self._report(WORLD).failures, 0)

    def test_torque_cap_mismatch_fails(self):
        bad = WORLD.replace("<effort>1.4</effort>", "<effort>1.5</effort>", 1)
        report = self._report(bad)
        torque = [c for c in report.checks if c["check"] == "torque_cap"]
        self.assertEqual(torque[0]["status"], "FAIL")
        self.assertGreaterEqual(report.failures, 1)


if __name__ == "__main__":
    unittest.main()
