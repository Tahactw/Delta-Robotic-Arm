"""Exact static contract for octave-pid-b/06-octave-runtime-A15.md (#598).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-b" / "06-octave-runtime-A15.md"


class TestOctaveRuntimeA15ExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 2239)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "7060306360932cc30576761f2e3e2286137d45283735d93eacd6fd0bf6d63df1")

    def test_title_and_ordered_headings(self):
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("#")]
        self.assertEqual(headings, [
            "# Octave PID-B — GNU Octave runtime / run-evidence support (Agent 15)",
            "## Runtime route found and verified on this VM",
            "## A16 script inspected (not edited, not duplicated)",
            "## Run evidence: exact blocker",
            "## Coordination",
            "## Update — Barry runner evidence verified statically",
        ])


if __name__ == "__main__":
    unittest.main()
