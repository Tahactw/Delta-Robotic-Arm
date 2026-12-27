"""gen_world model/include names vs DeltaFixed config pin (#1010, A1).

Static only: read gazebo-dynamic/scripts/gen_world.py as text and
parse models/DeltaFixed/model.config as XML; never import or
execute gen_world. Pins current divergence exactly.
"""
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GEN_WORLD = ROOT / "gazebo-dynamic" / "scripts" / "gen_world.py"
MODEL_CONFIG = ROOT / "models" / "DeltaFixed" / "model.config"


class GenWorldModelNamesParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = GEN_WORLD.read_text(encoding="utf-8")
        cls.config = ET.parse(MODEL_CONFIG).getroot()

    def test_config_identity(self):
        self.assertEqual(self.config.tag, "model")
        self.assertEqual(self.config.findtext("name"), "DeltaFixed")
        self.assertEqual(self.config.findtext("version"), "3.0.0")
        sdf = self.config.find("sdf")
        self.assertEqual(sdf.text, "model.sdf")
        self.assertEqual(sdf.get("version"), "1.10")

    def test_gen_world_never_includes_deltafixed(self):
        # Divergence, pinned as-is: gen_world builds the robot inline
        # and never includes the DeltaFixed model -- no <include>, no
        # model:// URI, and the name DeltaFixed appears nowhere.
        self.assertNotIn("DeltaFixed", self.src)
        self.assertNotIn("<include", self.src)
        self.assertNotIn("model://", self.src)
        self.assertNotIn("model.sdf", self.src)

    def test_inline_model_name_inventory(self):
        # Every literal <model name="..."> gen_world emits, in source
        # order: the robot is delta_robot (not DeltaFixed), cube/box
        # names are templated, rails are templated by sign.
        names = re.findall(r'<model name="([^"]*)"', self.src)
        self.assertEqual(names, [
            "delta_robot", "{name}", "{name}", "ground", "studio",
            "conveyor", "rail{sgn}", "sort_table", "main_cam",
            "vision_cam", "closeup_cam",
        ])
        self.assertEqual(re.findall(r'<world name="([^"]*)"', self.src),
                         ["delta_world"])

    def test_sdf_version_divergence(self):
        # The generated world declares SDF 1.9 while model.config
        # declares its model.sdf as 1.10.
        self.assertEqual(re.findall(r'<sdf version="([^"]*)"', self.src),
                         ["1.9"])
        self.assertNotEqual(
            re.findall(r'<sdf version="([^"]*)"', self.src)[0],
            self.config.find("sdf").get("version"))


if __name__ == "__main__":
    unittest.main()
