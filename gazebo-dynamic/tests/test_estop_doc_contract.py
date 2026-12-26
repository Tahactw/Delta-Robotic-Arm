"""Static contract for gazebo-dynamic/ESTOP.md (#400). Text only, no sim."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ESTOP = ROOT / "gazebo-dynamic" / "ESTOP.md"
LITERALS = [
    "Topic: `/delta/estop` — ROS2 `std_msgs/Bool`, gz `gz.msgs.Boolean`.",
    "Engage: publish `true`. Latched in DeltaControl plugin: motor torque",
    "forced to 0, integrator cleared, suction released, joint/suction",
    "commands ignored while latched.",
    "Reset: publish explicit `false`, then re-send joint/suction commands",
    "(commands sent while latched are dropped, not queued).",
    "Bridge: `delta_bridge` forwards ROS2 `/delta/estop` to gz `/delta/estop`.",
    "Verify: plugin stderr `[DeltaControl] estop=1`; control log tau columns 0.",
    "Physics evidence (seed7/42, spin, suction-lateral) is the Dash gate;",
    "CI/static tests alone do not prove the halt in sim.",
]
FORBIDDEN = ["auto-reset", "auto reset", "commands are queued",
             "halt proven", "physics verified", "gate passed"]


def errors(text):
    errs = [f"literal missing: {lit}" for lit in LITERALS if lit not in text]
    errs += [f"bound upgraded: {lit}" for lit in FORBIDDEN
             if lit in text.lower()]
    return errs


class EstopDocContract(unittest.TestCase):
    def setUp(self):
        self.text = ESTOP.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace(
            "dropped, not queued", "queued for replay")))
        self.assertTrue(errors(self.text.replace(
            "is the Dash gate;", "gate passed;")))
        self.assertTrue(errors(self.text.replace(
            "publish explicit `false`", "auto-reset")))
        self.assertTrue(errors(self.text.replace(
            "motor torque\n  forced to 0", "motor torque held")))


if __name__ == "__main__":
    unittest.main()
