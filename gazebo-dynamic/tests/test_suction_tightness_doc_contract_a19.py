"""Static contract test for gazebo-dynamic/SUCTION_TIGHTNESS.md (#408).

Read-only text: seed 7/42 evidence, latch/model bounds, proxy bound,
#83 analytic bound, k=900/c=30 defect bound. No simulation.
"""
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic" / "SUCTION_TIGHTNESS.md"


class TestSuctionTightnessDocContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.txt = DOC.read_text(encoding="utf-8")

    def test_seed_evidence_6_of_6_loose_not_rigid(self):
        for token in ("6/6", "sorted = verified = 6/6",
                      "8–10", "18–20", "spring-damper"):
            self.assertIn(token, self.txt)
        # looseness explicit, not a weld/rigid claim
        self.assertIn("weld", self.txt)

    def test_model_bounds_latch_and_law(self):
        for token in ("serr < 28 mm", "180", "8 N"):
            self.assertIn(token, self.txt)

    def test_baseline_proxy_bound(self):
        self.assertIn("180·serr", self.txt)
        self.assertIn("6.76 N", self.txt)
        self.assertIn("6.45 N", self.txt)

    def test_83_analytic_only_bound(self):
        for token in ("9.10", "20.20", "0.19", "0.41", "#83"):
            self.assertIn(token, self.txt)

    def test_83_exact_bound_phrases_no_upgrade(self):
        # Exact analytic/model-only bound phrases from the doc.
        for token in ("قبل/بعد تحليلي", "نموذج كتلة نقطية",
                      "الأرقام التحليلية أدناه تصف القانون المستهدف فقط",
                      "هذا تحليل نموذج لا بديل عن بوابة Gazebo"):
            self.assertIn(token, self.txt)
        # Upgraded wording must fail: analytic numbers are not measured.
        for forbidden in ("Gazebo-measured", "measured in Gazebo",
                          "بوابة Gazebo ناجحة للأرقام التحليلية"):
            self.assertNotIn(forbidden, self.txt)

    def test_defect_exact_bound_phrases_no_hardware_upgrade(self):
        for token in ("وهو عيب مفتوح", "ولا تُستخدم قيم 900/30 كهاردوير",
                      "الدين الفيزيائي مفتوح"):
            self.assertIn(token, self.txt)
        for forbidden in ("900/30 hardware", "hardware values 900/30",
                          "قيم 900/30 كهاردوير معتمدة"):
            self.assertNotIn(forbidden, self.txt)

    def test_defect_bound_explicit(self):
        for token in ("k=900/c=30", "#120/#124", "180/10",
                      "compile", "sorted/verified"):
            self.assertIn(token, self.txt)
        # defect values must never be presented as hardware values:
        # doc states they are not used as hardware (Arabic bound present)
        self.assertIn("900/30", self.txt)


if __name__ == "__main__":
    unittest.main()
