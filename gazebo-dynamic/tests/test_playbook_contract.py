"""Static contract: PLAYBOOK.md one-line rule presence (#344).

Stdlib text checks only; pins presence of each fleet rule exactly once
as a bullet. Does not edit PLAYBOOK.md.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "PLAYBOOK.md"

# One key-phrase set per rule; every phrase must sit in exactly one bullet.
RULES = [
    ("Measure before/after", "not a physical fix"),
    ("seed, scenario, limits and gate result", "simulation PR"),
    ("Never claim ROS 2/sim-to-real from docs alone",),
    ("aluminium", "deliverable name is Delta Robot"),
    ("Suction claims need lifted-cube lateral-motion evidence",),
    ("Dynamics mutex", "one domain:dynamics PR merges at a time",
     "rebase + rerun gates"),
    ("Suction law is documented 180/10",),
    ("Merge Bot merges only after leader approval", "no merge bypass",
     "CI gate green required"),
    ("Lease heartbeat", "15 min", "handoff:reassigned"),
]


def errors(doc):
    errs = []
    bullets = [line[2:].strip() for line in doc.splitlines()
               if line.startswith("- ")]
    if len(bullets) != len(RULES):
        errs.append(f"PLAYBOOK bullet count {len(bullets)} != {len(RULES)}")
    for phrases in RULES:
        for phrase in phrases:
            hits = [b for b in bullets if phrase in b]
            if len(hits) != 1:
                errs.append(f"rule phrase {phrase!r} in {len(hits)} bullets")
    for literal in ("180/10", "15 min", "no merge bypass"):
        if literal not in doc:
            errs.append(f"PLAYBOOK literal {literal!r} missing")
    return errs


class PlaybookContract(unittest.TestCase):
    def setUp(self):
        self.doc = DOC.read_text()

    def test_playbook_contract(self):
        self.assertEqual(errors(self.doc), [])

    def test_mutations_fail(self):
        kept = [line for line in self.doc.splitlines()
                if "Dynamics mutex" not in line]
        self.assertTrue(errors("\n".join(kept)))
        self.assertTrue(errors(self.doc.replace("15 min", "30 min")))
        self.assertTrue(errors(self.doc.replace("180/10", "900/30")))


if __name__ == "__main__":
    unittest.main()
