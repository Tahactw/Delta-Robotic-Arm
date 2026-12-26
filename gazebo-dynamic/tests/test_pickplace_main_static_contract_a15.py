"""Static exact-pin contract pickplace/scripts/main.py (#500)."""
import ast, hashlib, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "scripts" / "main.py"
EXPECTED_SIZE = 11555
EXPECTED_SHA256 = (
    "1a58f4130dd46b1a422cbdeaed8607cb9caab57a7d2d72c62010ff4e0849b086")
DEFS = ["log_event", "publish_robot", "suction", "on_clock",
        "on_main_image", "on_vision_image", "on_pose", "Controller",
        "main"]
LITERALS = [
    "import json, math, os, sys, time", "import numpy as np",
    "from gz.sim8 import Server, ServerConfig",
    "from gz.transport13 import Node",
    "from gz.msgs10.image_pb2 import Image",
    "from PIL import Image as PILImage", "import cv2",
    "import robot, vision",
    'BELT_SPEED = float(os.environ.get("BELT_SPEED", "0.05"))',
    'BOX_X = {"red": -0.115, "green": 0.0, "blue": 0.115}',
    "BOX_Y = 0.145", "HOME = np.array([0.0, 0.0, 0.125])",
    "HOVER_Z, PICK_Z, CARRY_Z = 0.110, 0.080, 0.150",
    'FRAMES = os.path.join(ROOT, "frames")',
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
        tree = ast.parse(text)
        defs = [n.name for n in tree.body
                if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
        if defs != DEFS:
            errs.append(f"defs: {defs}")
        if not ast.get_docstring(tree):
            errs.append("docstring missing")
    except SyntaxError as e:
        errs.append(f"parse: {e}")
    return errs


class PickplaceMain(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for app in ["# Verified canonical version.\n",
                    "# تم التحقق من هذا السكربت.\n",
                    "# نتائج موثوقة.\n",
                    "# arbitrary extra line\n"]:
            self.assertTrue(errors(self.text + app), app)
        self.assertTrue(errors(self.text.replace(
            "import json, math, os, sys, time\n", "", 1)))
        # same-length rewording
        self.assertTrue(errors(self.text.replace(
            "BELT_SPEED", "BELT_SPFED", 1)))
        self.assertTrue(errors(self.text.replace(
            "class Controller:", "class Controllez:", 1)))


if __name__ == "__main__":
    unittest.main()
