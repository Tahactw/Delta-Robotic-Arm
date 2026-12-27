"""Static contract: octave-pid-b verification vs FINAL-REPORT (#764)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VER = ROOT / "octave-pid-b" / "05-verification-A20.md"
FIN = ROOT / "octave-pid-b" / "final" / "FINAL-REPORT-octave-pid-B.md"


def check(ver, fin):
    errors = []
    for name, text, anchors in [
        ("verification", ver, ["Issue #189", "no new Gazebo simulation was run",
                               "No invented numbers", "not-measured",
                               "pid_compare.json"]),
        ("final", fin, ["Final report and video evidence",
                        "No new Gazebo simulation (sim HOLD respected)",
                        "No invented numbers", "not-measured",
                        "GNU Octave 8.4.0", "pid_compare.json"]),
    ]:
        for anchor in anchors:
            if anchor not in text:
                errors.append(f"{name} anchor {anchor!r} missing")
        if text.count("not-measured") < 3:
            errors.append(f"{name} not-measured count low")
    return errors


class TestOctaveVerificationParityContract(unittest.TestCase):
    def setUp(self):
        self.ver = VER.read_text()
        self.fin = FIN.read_text()

    def test_contract(self):
        self.assertEqual(check(self.ver, self.fin), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.ver.replace("not-measured", "measured"),
                              self.fin))
        self.assertTrue(check(self.ver,
                              self.fin.replace("No invented numbers",
                                               "Invented numbers")))


if __name__ == "__main__":
    unittest.main()
