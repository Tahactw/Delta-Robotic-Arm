"""hardware_interface.json vs SPEC consistency (#238). Agent 2."""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent


class HwInterfaceContract(unittest.TestCase):
    def setUp(self):
        self.contract = json.loads((ROOT / "hardware_interface.json").read_text())
        self.spec = (REPO / "SPEC.md").read_text()

    def test_required_keys_and_topics(self):
        for key in ("contract", "version", "signals", "limits", "log_columns"):
            self.assertIn(key, self.contract)
        names = {s["name"] for s in self.contract["signals"]}
        for topic in ("/delta/joint_cmd", "/delta/suction", "/delta/phase"):
            self.assertIn(topic, names)
            self.assertIn(topic, self.spec)

    def test_torque_cap_matches_spec(self):
        self.assertEqual(self.contract["limits"]["torque_cap_nm"], 1.40)
        m = re.search(r"torque cap:\s*\*\*([0-9.]+) N·m\*\*", self.spec)
        self.assertIsNotNone(m)
        self.assertEqual(float(m.group(1)), 1.40)

    def test_no_topic_drift(self):
        spec_topics = set(re.findall(r"`(/delta/[a-z_]+)`", self.spec))
        contract_topics = {s["name"] for s in self.contract["signals"]
                           if s["name"].startswith("/delta/")}
        self.assertEqual(contract_topics, spec_topics)


if __name__ == "__main__":
    unittest.main()
