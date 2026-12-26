"""Exact static contract for gazebo-dynamic/ROS2_VERIFY.md (#552).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ROS2_VERIFY.md"


class TestRos2VerifyExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 7311)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "a813b16659cb12ae9c5628fe19b349bbae39daba9fdf06ff9304fd6ee1fb607b")

    def test_title_and_ordered_headings(self):
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("#")]
        self.assertEqual(len(headings), 6)
        self.assertTrue(headings[0].endswith("(Issue #75)"))
        self.assertEqual([h.split()[1] for h in headings[1:]],
                         ["1.", "2.", "3.", "4.", "5."])


if __name__ == "__main__":
    unittest.main()
