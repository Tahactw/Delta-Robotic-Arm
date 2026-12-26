"""Static contract test for PLAYBOOK.md (Issue #398).

Read-only: dynamics mutex, suction law, Merge Bot rule, lease
heartbeat, honesty bounds. No simulation, no invented numbers.
"""
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
PLAYBOOK = ROOT / "PLAYBOOK.md"


class TestPlaybookContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.txt = PLAYBOOK.read_text(encoding="utf-8")

    def test_dynamics_mutex(self):
        self.assertIn("Dynamics mutex: one domain:dynamics PR merges at a time", self.txt)
        self.assertIn("stale branch = rebase + rerun gates", self.txt)

    def test_suction_law(self):
        self.assertIn("Suction law is documented 180/10", self.txt)
        self.assertIn("do not retune without physical gate evidence", self.txt)

    def test_merge_bot_rule(self):
        self.assertIn("Merge Bot merges only after leader approval", self.txt)
        self.assertIn("no merge bypass, CI gate green required", self.txt)

    def test_lease_heartbeat(self):
        self.assertIn("claim expires after 15 min without heartbeat/commit", self.txt)
        self.assertIn("expiry = handoff:reassigned + last-state summary", self.txt)

    def test_honesty_bounds(self):
        for token in ("a merged audit is not a physical fix",
                      "State seed, scenario, limits and gate result in every simulation PR",
                      "Never claim ROS 2/sim-to-real from docs alone",
                      "Suction claims need lifted-cube lateral-motion evidence, not only no-drop"):
            self.assertIn(token, self.txt)


if __name__ == "__main__":
    unittest.main()
