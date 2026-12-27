"""Exact static contract for results/pid_pd/error.svg (#636).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "results" / "pid_pd" / "error.svg"


class TestPidPdErrorSvgExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 72195)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "118fdcd6543dffdf746bb5e403fa367e5a3c4a228aaedecd5638edc18ae0c50c")

    def test_first_title_labels_closing(self):
        lines = self.txt.splitlines()
        self.assertEqual(
            lines[0],
            '<svg xmlns="http://www.w3.org/2000/svg" width="720" '
            'height="360" font-family="sans-serif" font-size="12">')
        self.assertEqual(lines[-1], "</svg>")
        labels = re.findall(r"<text[^>]*>([^<]*)</text>", self.txt)
        self.assertEqual(labels, ["Tracking error (analytic)",
                                  "err (rad)", "t (s)", "PID", "PD"])


if __name__ == "__main__":
    unittest.main()
