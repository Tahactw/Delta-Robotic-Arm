"""Exact static contract for pickplace DeltaFixed model.config (#804).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static XML parse only, no simulation.
"""
import hashlib
import pathlib
import unittest
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "models" / "DeltaFixed" / "model.config"


class TestPickplaceModelConfigExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 487)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "9d3046a8ae4f79f806ca1055bbf964c8f0be3098a273687c4fa01f68e2f509db")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 8)
        root = ET.fromstring(self.data.decode("utf-8"))
        self.assertEqual(root.tag, "model")
        self.assertEqual([c.tag for c in root],
                         ["name", "version", "sdf", "author", "description"])
        self.assertEqual(root.findtext("name"), "DeltaFixed")
        self.assertEqual(root.findtext("version"), "3.0.0")
        self.assertEqual(root.find("sdf").get("version"), "1.10")
        self.assertEqual(root.findtext("sdf"), "model.sdf")


if __name__ == "__main__":
    unittest.main()
