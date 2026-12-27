"""Static contract: verification vs FINAL-REPORT claim parity (#764)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VERIFICATION = ROOT / "octave-pid-b" / "05-verification-A20.md"
FINAL = (ROOT / "octave-pid-b" / "final"
         / "FINAL-REPORT-octave-pid-B.md")

# Shared anchors both documents state; values must agree.
SHARED = [
    "not-measured",
    "GNU Octave 8.4.0",
    "0.261871",
    "0.266006",
    "0.901761",
    "0.867174",
    "0.274808",
    "2.704360",
    "0.279714",
    "2.901520",
    "3,539",
    "357,954",
]
VERIFICATION_ANCHORS = [
    "# octave-pid-B — A20 independent verification (Issue #189)",
    "Sim HOLD: no new Gazebo simulation was run.",
    "No invented numbers; absent data is marked `not-measured`.",
    "peak torque sits at the\n1.40 N*m cap in all four cases",
    "## Final verdicts 2026-12-26 19:19 Africa/Cairo",
]
FINAL_ANCHORS = [
    "# octave-pid-B — Final report and video evidence (Barry)",
    "Existing Delta project data only. No new Gazebo simulation "
    "(sim HOLD respected).",
    "No invented numbers. Absent data is explicit `not-measured`.",
    "## Bench/analytic results (NOT Gazebo)",
    "## Gazebo-measured results (existing logs, PID ki=1.2)",
    "## Explicit not-measured / blockers",
    "cap=1.4 N·m",
]
# Neither document may claim a measured PD Gazebo result.
FORBIDDEN = ["PD Gazebo-measured", "PD seed42 result: 6/6"]


def check(verification, final):
    errors = []
    for anchor in VERIFICATION_ANCHORS:
        if anchor not in verification:
            errors.append(f"verification anchor missing {anchor!r}")
    for anchor in FINAL_ANCHORS:
        if anchor not in final:
            errors.append(f"final anchor missing {anchor!r}")
    for anchor in SHARED:
        if anchor not in verification:
            errors.append(f"shared anchor missing in verification "
                          f"{anchor!r}")
        if anchor not in final:
            errors.append(f"shared anchor missing in final {anchor!r}")
    for text, name in ((verification, "verification"), (final, "final")):
        for phrase in FORBIDDEN:
            if phrase in text:
                errors.append(f"{name} forbidden claim {phrase!r}")
    return errors


class TestVerificationFinalReportParityContract(unittest.TestCase):
    def setUp(self):
        self.verification = VERIFICATION.read_text()
        self.final = FINAL.read_text()

    def test_contract(self):
        self.assertEqual(check(self.verification, self.final), [])

    def test_mutations_fail(self):
        self.assertTrue(check(
            self.verification.replace("0.261871", "0.261872"),
            self.final))
        self.assertTrue(check(
            self.verification,
            self.final.replace("NOT Gazebo", "Gazebo")))
        self.assertTrue(check(
            self.verification.replace("not-measured", "measured"),
            self.final))


if __name__ == "__main__":
    unittest.main()
