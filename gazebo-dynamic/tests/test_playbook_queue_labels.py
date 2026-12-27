"""PLAYBOOK.md status labels vs queue.yml label strings (#1082).

Divergence pinned: PLAYBOOK names only handoff:reassigned; queue.yml
uses the four status:* labels and not handoff:reassigned.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LABEL = r"(?:status|leader|merge|handoff|queue):[a-z-]+"


def errors(playbook, queue):
    errs = []
    pb = set(re.findall(LABEL, playbook))
    q = set(re.findall(LABEL, queue))
    if pb != {"handoff:reassigned"}:
        errs.append(f"PLAYBOOK labels drifted: {sorted(pb)}")
    if q != {"status:blocked", "status:in-progress", "status:ready", "status:review"}:
        errs.append(f"queue.yml labels drifted: {sorted(q)}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.pb = (ROOT / "PLAYBOOK.md").read_text()
        self.q = (ROOT / ".github/workflows/queue.yml").read_text()

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.pb, self.q), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.pb, self.q.replace("status:ready", "status:queued")))


if __name__ == "__main__":
    unittest.main()
