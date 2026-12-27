"""Exact static contract for ros2/delta_description/package.xml (#1739).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes/text read only, source never executed.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "delta_description" / "package.xml"


class TestDeltaDescriptionPackageXmlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 481)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "ebfb73a92b392774119ebc73e9372e5fc2a2c72238b6db70d64d91e2e08756bb")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 12)
        self.assertEqual(self.lines[0], '<?xml version="1.0"?>')
        self.assertEqual(self.lines[-1], "</package>")
        text = self.data.decode("utf-8")
        self.assertIn("<name>delta_description</name>", text)
        self.assertIn("<version>0.1.0</version>", text)
        self.assertIn("<license>Apache-2.0</license>", text)


if __name__ == "__main__":
    unittest.main()
