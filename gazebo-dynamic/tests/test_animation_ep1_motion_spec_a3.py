"""Static contract: ANIMATION_EP1_MOTION_SPEC.md motion values (animation-ep1-A).

Pins the spec's canvas, zoom/pan/glow/transition/static numbers and the
honesty rules inherited from VISUALS.md/SPEC.md. Stdlib only; no render.
"""
import pathlib
import unittest

SPEC = pathlib.Path(__file__).resolve().parents[1] / "ANIMATION_EP1_MOTION_SPEC.md"


class AnimationEp1MotionSpecTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = SPEC.read_text(encoding="utf-8")

    def test_sections_present(self):
        for heading in ("## Zoom", "## Pan", "## Glow", "## Transitions",
                        "## Static", "## Acceptance checklist"):
            self.assertIn(heading, self.text)

    def test_canvas_and_zoom_values(self):
        for token in ("1280x720", "48 px", "30 fps", "1.60 maximum",
                      "0.45 per second", "0.02 scale"):
            self.assertIn(token, self.text)

    def test_pan_and_glow_values(self):
        for token in ("180 px/s", "(217,31,31)", "(26,166,64)",
                      "(26,77,230)", "total 1.20 s",
                      "no more than 2 glow pulses per second"):
            self.assertIn(token, self.text)

    def test_static_holds_and_fallback(self):
        for token in ("at least 0.8 s", "Title hold: 1.6 s",
                      "End-card hold: 2.0 s", "Static fallback"):
            self.assertIn(token, self.text)

    def test_honesty_rules(self):
        for token in ("Delta Robot", "1.40 N·m", "never live HUD claims",
                      "seed and scenario", "no sim-to-real"):
            self.assertIn(token, self.text)


if __name__ == "__main__":
    unittest.main()
