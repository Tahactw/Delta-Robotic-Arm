"""Static exact-pin contract pickplace/scripts/compose_video.py (#481)."""
import ast, hashlib, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "scripts" / "compose_video.py"
EXPECTED_SIZE = 3641
EXPECTED_SHA256 = (
    "83ceb322b054121695c4369e2874a7ac407c9738c17289fed33fe20689a7a253")
LITERALS = [
    "#!/usr/bin/env python3",
    "Compose presentation video: main view + vision inset",
    "import json, os, sys",
    "from PIL import Image, ImageDraw, ImageFont",
    '"run_summary.json"', '"frames", "composed"',
    "font(30, True), font(24, True), font(19)",
    'COLORS = {"red": (217, 31, 31), "green": (26, 166, 64), '
    '"blue": (26, 77, 230)}',
    'summary["events"]', 'summary["vision_log"]', 'summary["results"]',
    "def status_at(t):", "def counters_at(t):", "def vision_at(t):",
    "(1280, 720)",
]


def errors(text):
    errs = []
    raw = text.encode()
    if len(raw) != EXPECTED_SIZE:
        errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest() != EXPECTED_SHA256:
        errs.append("exact whole-source pin differs")
    for lit in LITERALS:
        if lit not in text:
            errs.append(f"missing: {lit}")
    try:
        ast.parse(text)
    except SyntaxError as e:
        errs.append(f"parse: {e}")
    return errs


class ComposeVideo(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for app in ["# Verified canonical version.\n",
                    "# Approved official.\n",
                    "# تم التحقق من هذا السكربت.\n",
                    "# نتائج موثوقة.\n",
                    "# harmless note\n"]:
            self.assertTrue(errors(self.text + app), app)
        # removal and rewording
        self.assertTrue(errors(self.text.replace(
            "import json, os, sys\n", "", 1)))
        self.assertTrue(errors(self.text.replace(
            "Compose presentation video", "Make presentation video", 1)))
        self.assertTrue(errors(self.text.replace(
            "(1280, 720)", "(640, 360)", 1)))


if __name__ == "__main__":
    unittest.main()
