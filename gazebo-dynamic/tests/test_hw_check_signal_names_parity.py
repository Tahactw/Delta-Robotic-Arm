"""hw_interface_check REQUIRED_SIGNALS vs hw json signals (#1229).

Divergence pinned: checker requires 5 of the 7 json signals;
belt topic and joint_velocity_feedback are not required by it.
"""
import ast
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REQUIRED = {"/delta/joint_cmd", "/delta/suction", "/delta/phase",
            "joint_position_feedback", "joint_torque_cmd"}
NOT_REQUIRED = {"/model/conveyor/link/belt/track_cmd_vel",
                "joint_velocity_feedback"}


def required_signals(script):
    for node in ast.walk(ast.parse(script)):
        if isinstance(node, ast.Assign) and any(
                isinstance(t, ast.Name) and t.id == "REQUIRED_SIGNALS"
                for t in node.targets):
            return {e.value for e in node.value.elts}
    return set()


def errors(script, hw):
    errs = []
    if required_signals(script) != REQUIRED:
        errs.append(f"REQUIRED_SIGNALS drifted: {sorted(required_signals(script))}")
    names = {s["name"] for s in hw["signals"]}
    if not REQUIRED <= names:
        errs.append("json signals missing required names")
    if names - REQUIRED != NOT_REQUIRED:
        errs.append(f"json-only signals drifted: {sorted(names - REQUIRED)}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.hw = json.loads((GD / "hardware_interface.json").read_text())

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.hw), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s.replace('"/delta/phase"', '"/delta/stage"'), self.hw))


if __name__ == "__main__":
    unittest.main()
