"""Exact static contract for pickplace DeltaFixed model.sdf (#798).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static XML parse only, no simulation.
"""
import hashlib
import pathlib
import unittest
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "models" / "DeltaFixed" / "model.sdf"


class TestPickplaceDeltaFixedExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 13825)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "5dc61234d3f3d45c8aeed6fe770d83481ceb955033da299e0fec5faab482ad7f")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 205)
        self.assertEqual(self.lines[0], '<?xml version="1.0"?>')
        self.assertEqual(self.lines[-1], "</sdf>")
        root = ET.fromstring(self.data.decode("utf-8"))
        self.assertEqual(root.get("version"), "1.10")
        model = root.find("model")
        self.assertEqual(model.get("name"), "DeltaFixed")
        self.assertEqual(model.findtext("self_collide"), "false")
        self.assertEqual([link.get("name") for link in model.findall("link")],
                         ["base_link", "upperarm_1", "forearm_1_1",
                          "forearm_1_2", "upperarm_2", "forearm_2_1",
                          "forearm_2_2", "upperarm_3", "forearm_3_1",
                          "forearm_3_2", "end_effector"])
        self.assertEqual(len(model.findall("joint")), 16)
        self.assertEqual([p.get("name") for p in model.findall("plugin")], [
            "gz::sim::systems::JointPositionController"] * 3 + [
            "gz::sim::systems::PosePublisher",
            "gz::sim::systems::JointStatePublisher"])


if __name__ == "__main__":
    unittest.main()
