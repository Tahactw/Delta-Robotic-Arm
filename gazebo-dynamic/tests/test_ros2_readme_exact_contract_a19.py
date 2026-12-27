"""Exact static contract for ros2/README.md (#1695).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes/text read only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "README.md"


class TestRos2ReadmeExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 2790)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "37563e9af0a9704209a8aa918be21a880da4432de7ea0d5422948a206651f63b")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 59)
        self.assertEqual(self.lines[0], "# ROS2 bridge / URDF stage (issue #85)")
        self.assertEqual(
            self.lines[-1],
            "Belt command and joint feedback topics are not bridged in this stage.")


if __name__ == "__main__":
    unittest.main()
