"""DeltaFixed model.sdf STL/OBJ twin parity (#870). Text/XML only."""
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STL_DIR = ROOT / "models" / "DeltaFixed"
OBJ_DIR = ROOT / "pickplace" / "models" / "DeltaFixed"


class DeltaFixedTwin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stl = (STL_DIR / "model.sdf").read_bytes()
        cls.obj = (OBJ_DIR / "model.sdf").read_bytes()

    def test_same_byte_length_and_anchors(self):
        self.assertEqual(len(self.stl), len(self.obj))
        self.assertEqual(len(self.stl), 13825)
        for raw in (self.stl, self.obj):
            text = raw.decode("utf-8")
            self.assertIn('<sdf version="1.10">', text)
            self.assertIn('<model name="DeltaFixed">', text)
            self.assertIn("<mass>5.0</mass>", text)
            self.assertIn("<scale>0.001 0.001 0.001</scale>", text)

    def test_identical_after_mesh_extension_normalization(self):
        stl = self.stl.decode("utf-8").replace(".stl", ".EXT")
        obj = self.obj.decode("utf-8").replace(".obj", ".EXT")
        self.assertEqual(stl, obj)

    def test_same_link_visual_joint_names_poses_inertials(self):
        def structure(raw):
            root = ET.fromstring(raw)
            names = {}
            for tag in ("link", "visual", "joint"):
                names[tag] = sorted(e.get("name") for e in root.iter(tag))
            poses = sorted(e.text.strip() for e in root.iter("pose")
                           if e.text)
            masses = sorted(e.text.strip() for e in root.iter("mass"))
            return names, poses, masses
        self.assertEqual(structure(self.stl), structure(self.obj))

    def test_referenced_meshes_exist_with_matching_extension(self):
        for raw, base, ext in ((self.stl, STL_DIR, ".stl"),
                               (self.obj, OBJ_DIR, ".obj")):
            uris = re.findall(r"model://DeltaFixed/meshes/([\w.]+)",
                              raw.decode("utf-8"))
            self.assertEqual(len(uris), 11)
            for name in uris:
                self.assertTrue(name.endswith(ext), name)
                self.assertTrue((base / "meshes" / name).exists(), name)


if __name__ == "__main__":
    unittest.main()
