"""make_assets.py asset path names vs VISUALS.md anchors (#1236).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "make_assets.py"
DOC = GD / "VISUALS.md"


class MakeAssetsVisualsParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_asset_paths_in_script(self):
        self.assertIn('"results", "delta_gazebo.mp4"', self.script)
        self.assertIn('"results", "assets"', self.script)
        self.assertIn('"results", "run_result.json"', self.script)
        self.assertIn('"contact_sheet_1fps.png"', self.script)
        self.assertIn('"pick_clip.gif"', self.script)
        self.assertIn('f"still_{name}.png"', self.script)
        self.assertIn("(1280, 720)", self.script)

    def test_visuals_anchors(self):
        self.assertIn("results/assets/", self.flat)
        self.assertIn("contact_sheet_1fps.png", self.flat)
        self.assertIn("stills pick/carry/place, GIF, 1 fps contact sheet",
                      self.flat)
        self.assertIn("1280x720 H.264", self.flat)
        self.assertIn("scripts/make_assets.py", self.flat)

    def test_moment_names_agree(self):
        for name in ("pick", "carry", "place"):
            self.assertIn(f'"{name}"', self.script)
        self.assertIn("pick/carry/place stills", self.flat)


if __name__ == "__main__":
    unittest.main()
