"""config_check.py expected keys vs hardware_interface.json (#945).

Cross-file parity/divergence pin, AST/JSON only; neither target is
imported or executed and no runtime behaviour is asserted.
"""
import ast
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "config_check.py"
CONTRACT = GD / "hardware_interface.json"
EXPECTED_CHECKS = {"belt_speed", "belt_track_bounds", "torque_cap",
                   "suction_cap", "seeds", "seed_in_sdf"}
EXPECTED_TOP_KEYS = {"contract", "version", "source_of_truth", "signals",
                     "limits", "safety", "log_columns",
                     "sim_real_boundary"}


def report_check_names():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) \
                and n.func.attr == "add" and len(n.args) >= 2 \
                and isinstance(n.args[1], ast.Constant):
            names.add(n.args[1].value)
    return names


class ConfigCheckHwJsonParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.checks = report_check_names()
        cls.contract = json.loads(CONTRACT.read_text(encoding="utf-8"))

    def test_check_names_and_json_top_keys_exact(self):
        self.assertEqual(self.checks, EXPECTED_CHECKS)
        self.assertEqual(set(self.contract), EXPECTED_TOP_KEYS)
        self.assertEqual(self.contract["contract"],
                         "delta-hardware-interface")
        self.assertEqual(self.contract["version"], 1)

    def test_torque_and_suction_mapping_agree(self):
        limits = self.contract["limits"]
        self.assertIn("torque_cap", self.checks)
        self.assertEqual(limits["torque_cap_nm"], 1.40)
        self.assertIn("suction_cap", self.checks)
        self.assertEqual(limits["suction"]["force_cap_n"], 8.0)
        self.assertEqual(limits["suction"]["engage_serr_m"], 0.028)

    def test_belt_mapping_and_seed_divergence(self):
        signals = {s["name"]: s for s in self.contract["signals"]}
        self.assertIn("belt_speed", self.checks)
        belt = signals["/model/conveyor/link/belt/track_cmd_vel"]
        self.assertIn("validated default 0.10 m/s", belt["note"])
        # Divergence pinned: config_check validates a seed set, the
        # hardware contract carries no seed key anywhere at top level.
        self.assertIn("seeds", self.checks)
        self.assertNotIn("seeds", self.contract)
        self.assertNotIn("seed", self.contract)


if __name__ == "__main__":
    unittest.main()
