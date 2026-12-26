"""Exact static contract for gazebo-dynamic/PID.md (#542).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "PID.md"


class TestPidExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 4349)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "d3829f8b7af76ed1047c0d61648649d06c9ec23b221fab2cebed42200dfda5d5")

    def test_title_and_ordered_headings(self):
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("#")]
        self.assertEqual(headings, [
            "# PID vs PD comparison (PID-A, issue #73)",
            "## Tuning (identical except ki)",
            "## Layer 1 — deterministic step bench (`scripts/pid_compare.py`)",
            "## Layer 2 — Gazebo same-scenario seed gates",
            "## Honest limits",
        ])


if __name__ == "__main__":
    unittest.main()
