"""Static contract: DOCS_AUDIT.md run defaults vs run.sh (#416).

Read-only text parsing only; run.sh is never executed and no target
module is imported. The audit's historical blob pins are historical
and are not asserted as current blobs.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "gazebo-dynamic" / "DOCS_AUDIT.md"
RUN_SH = ROOT / "gazebo-dynamic" / "run.sh"

EXPECTED_DEFAULTS = {"SEED": "7", "CUBES": "6", "BELT": "0.10"}
# Forwarding that must appear verbatim in run.sh.
RUN_FORWARDING = [
    'scripts/gen_world.py --seed "$SEED" --cubes "$CUBES"',
    'scripts/main.py --seed "$SEED" --cubes "$CUBES" --belt "$BELT"',
]
# Forwarding the audit records; it must keep naming the same flags.
AUDIT_FORWARDING = ['--seed "$SEED"', '--belt "$BELT"']


def defaults(text):
    """Map VAR -> default from ${VAR:-default} expansions in text."""
    found = {}
    for var, value in re.findall(r"\$\{(\w+):-([^}]*)\}", text):
        if var in EXPECTED_DEFAULTS:
            found.setdefault(var, set()).add(value)
    return found


def errors(audit_text, run_text):
    errs = []
    for name, text in (("DOCS_AUDIT.md", audit_text), ("run.sh", run_text)):
        found = defaults(text)
        for var, expected in EXPECTED_DEFAULTS.items():
            if found.get(var) != {expected}:
                errs.append(
                    f"{name}: {var} default {sorted(found.get(var, []))} "
                    f"!= [{expected}]"
                )
    for snippet in RUN_FORWARDING:
        if snippet not in run_text:
            errs.append(f"run.sh forwarding missing: {snippet}")
    for snippet in AUDIT_FORWARDING:
        if snippet not in audit_text:
            errs.append(f"DOCS_AUDIT.md forwarding missing: {snippet}")
    return errs


class DocsAuditContract(unittest.TestCase):
    def setUp(self):
        self.audit = AUDIT.read_text()
        self.run = RUN_SH.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.audit, self.run), [])

    def test_mutations_fail(self):
        # BELT default changed on one side only.
        self.assertTrue(errors(
            self.audit.replace("${BELT:-0.10}", "${BELT:-0.08}"), self.run))
        self.assertTrue(errors(
            self.audit, self.run.replace("${BELT:-0.10}", "${BELT:-0.08}")))
        # SEED default changed in run.sh.
        self.assertTrue(errors(
            self.audit, self.run.replace("${SEED:-7}", "${SEED:-42}")))
        # --seed forwarding dropped from run.sh.
        self.assertTrue(errors(
            self.audit, self.run.replace('--seed "$SEED" ', "")))
        # --belt forwarding dropped from the audit record.
        self.assertTrue(errors(
            self.audit.replace('--belt "$BELT"', "--belt"), self.run))


if __name__ == "__main__":
    unittest.main()
