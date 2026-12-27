"""KINEMATICS_NOTES geometry vs hardware_interface.json (#1014).

Exact divergence pinned: KINEMATICS_NOTES.md anchors Rb/Rp/L1/L2/ZB,
but hardware_interface.json carries no geometry values at all (signals,
limits, safety, log columns only). Shared anchors that do exist there
(torque cap, PID gains) are pinned for agreement.
"""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
GEOMETRY = {"Rb": "0.07465", "Rp": "0.0347", "L1": "0.1299",
            "L2": "0.3157", "ZB": "0.62"}


def errors(notes, hw):
    errs = []
    for name, value in GEOMETRY.items():
        if not re.search(rf"\| `{name}` \| {re.escape(value)} \|", notes):
            errs.append(f"KINEMATICS_NOTES {name} != {value}")
    flat = json.dumps(hw)
    for value in GEOMETRY.values():
        if value in flat:
            errs.append(f"hardware_interface.json gained geometry {value}; update pin")
    if hw["limits"]["torque_cap_nm"] != 1.4:
        errs.append("hardware torque cap != 1.4")
    pid = hw["limits"]["pid"]
    if (pid["kp"], pid["kd"], pid["ki"], pid["integral_clamp"]) != (8.0, 0.55, 1.2, 0.03):
        errs.append("hardware PID gains drifted")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.notes = (GD / "KINEMATICS_NOTES.md").read_text()
        self.hw = json.loads((GD / "hardware_interface.json").read_text())

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.notes, self.hw), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.notes.replace("| `L2` | 0.3157 |", "| `L2` | 0.3164 |"), self.hw))
        bad = json.loads(json.dumps(self.hw)); bad["limits"]["torque_cap_nm"] = 2.0
        self.assertTrue(errors(self.notes, bad))


if __name__ == "__main__":
    unittest.main()
