"""pickplace PRESENTATION.md claim/limitation anchors (#813). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "pickplace" / "PRESENTATION.md"


class PresentationAnchors(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = DOC.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", cls.text)

    def test_headings_present(self):
        headings = re.findall(r"^## (.+)$", self.text, flags=re.M)
        for expected in ("Problem", "System architecture"):
            self.assertIn(expected, headings)
        self.assertTrue(any(h.startswith("Results") for h in headings))
        self.assertTrue(any(h.startswith("Limitations") for h in headings))

    def test_claim_anchors(self):
        self.assertIn("195 parts", self.flat)
        self.assertIn("6/6 picked and sorted", self.flat)
        self.assertIn("50 mm/s", self.flat)

    def test_honest_kinematic_links_limitation(self):
        self.assertIn("robot links are kinematic (exact IK)", self.flat)
        self.assertIn("Robot link dynamics (motor torque, link inertia) "
                      "not simulated", self.flat)


if __name__ == "__main__":
    unittest.main()
