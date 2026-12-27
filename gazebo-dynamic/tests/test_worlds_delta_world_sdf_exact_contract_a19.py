"""Exact static contract for worlds/delta_world.sdf (#788).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static XML parse only, no simulation.
"""
import hashlib
import pathlib
import unittest
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "worlds" / "delta_world.sdf"


class TestDeltaWorldSdfExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 2856)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "83a295b0c172f298db1c847c4eaaf2d3927953700ccf132531e14195ea535ba1")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 70)
        self.assertEqual(self.lines[0], '<?xml version="1.0"?>')
        self.assertEqual(self.lines[-1], "</sdf>")
        root = ET.fromstring(self.data.decode("utf-8"))
        self.assertEqual((root.tag, root.get("version")), ("sdf", "1.10"))
        world = root.find("world")
        self.assertEqual(world.get("name"), "delta_world")
        self.assertEqual([c.tag for c in world], [
            "physics", "plugin", "plugin", "plugin", "plugin",
            "scene", "light", "model", "include", "model"])
        self.assertEqual(
            [(p.get("filename"), p.get("name"))
             for p in world.findall("plugin")], [
                ("gz-sim-physics-system", "gz::sim::systems::Physics"),
                ("gz-sim-user-commands-system",
                 "gz::sim::systems::UserCommands"),
                ("gz-sim-scene-broadcaster-system",
                 "gz::sim::systems::SceneBroadcaster"),
                ("gz-sim-sensors-system", "gz::sim::systems::Sensors")])
        self.assertEqual(world.findtext("include/uri"), "model://DeltaFixed")


if __name__ == "__main__":
    unittest.main()
