"""Contract mutation tests for hw_interface_check (#213). Agent 2."""
import copy
import json
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import hw_interface_check as hw

CONTRACT = Path(__file__).resolve().parent.parent / "hardware_interface.json"


class ContractMutations(unittest.TestCase):
    def setUp(self):
        self.good = json.loads(CONTRACT.read_text())

    def test_committed_contract_passes(self):
        self.assertEqual(hw.check(self.good), [])

    def test_torque_cap_drift_fails(self):
        bad = copy.deepcopy(self.good)
        bad["limits"]["torque_cap_nm"] = 1.41
        self.assertTrue(any("torque_cap_nm" in e for e in hw.check(bad)))

    def test_log_columns_length_and_tail_order_fail(self):
        short = copy.deepcopy(self.good)
        short["log_columns"] = short["log_columns"][:-1]
        self.assertTrue(any("log_columns" in e for e in hw.check(short)))
        swapped = copy.deepcopy(self.good)
        cols = swapped["log_columns"]
        i, j = cols.index("engaged"), cols.index("suction_force_n")
        cols[i], cols[j] = cols[j], cols[i]
        self.assertTrue(any("log_columns" in e for e in hw.check(swapped)))
        self.assertEqual(len(self.good["log_columns"]), 32)
        self.assertEqual(self.good["log_columns"][-8:],
                         ["engaged", "suction_force_n"] +
                         [f"spin{i}" for i in range(6)])

    def test_non_finite_anywhere_fails(self):
        for value in (math.inf, -math.inf, math.nan):
            bad = copy.deepcopy(self.good)
            bad["limits"]["nested"] = {"deep": [value]}
            self.assertTrue(any("non-finite" in e for e in hw.check(bad)))

    def test_missing_placeholders_fail(self):
        bad = copy.deepcopy(self.good)
        text = json.dumps(bad, ensure_ascii=False).replace("[يُستكمل", "[filled")
        bad = json.loads(text)
        self.assertTrue(any("placeholders" in e for e in hw.check(bad)))


if __name__ == "__main__":
    unittest.main()
