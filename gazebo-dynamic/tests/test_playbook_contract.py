"""Static contract: PLAYBOOK.md one-line rules present exactly once (#344)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "PLAYBOOK.md"

RULES = [
    "Measure before/after; a merged audit is not a physical fix.",
    "State seed, scenario, limits and gate result in every simulation PR.",
    "Never claim ROS 2/sim-to-real from docs alone",
    "aluminium; deliverable name is Delta Robot",
    "Suction claims need lifted-cube lateral-motion evidence",
    "Dynamics mutex: one domain:dynamics PR merges at a time; stale branch = rebase + rerun gates",
    "Suction law is documented 180/10; do not retune without physical gate evidence",
    "Merge Bot merges only after leader approval; no merge bypass, CI gate green required",
    "Lease heartbeat: claim expires after 15 min without heartbeat/commit; expiry = handoff:reassigned",
]


def check(text):
    errors = []
    bullets = [ln for ln in text.splitlines() if ln.startswith("- ")]
    for rule in RULES:
        hits = [b for b in bullets if rule in b]
        if len(hits) != 1:
            errors.append(f"rule {rule!r}: {len(hits)} bullet hits")
    for literal in ["180/10", "15 min", "no merge bypass"]:
        if literal not in text:
            errors.append(f"literal {literal} missing")
    return errors


class TestPlaybookContract(unittest.TestCase):
    def setUp(self):
        self.text = DOC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        lines = [ln for ln in self.text.splitlines() if "Dynamics mutex" not in ln]
        self.assertTrue(check("\n".join(lines)))
        self.assertTrue(check(self.text.replace("15 min", "30 min")))
        self.assertTrue(check(self.text.replace("180/10", "900/30")))


if __name__ == "__main__":
    unittest.main()
