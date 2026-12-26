"""Static contract: vision.py calibration constants vs README (#315).

Stdlib text/AST parsing only; no cv2/numpy import, no target execution.
"""
import ast
import math
import unittest
from pathlib import Path

GAZEBO = Path(__file__).resolve().parents[1]
VISION = GAZEBO / "scripts" / "vision.py"
README = GAZEBO / "README.md"


def parse_vision(src):
    tree = ast.parse(src)
    out = {"docstring": ast.get_docstring(tree) or ""}
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        if isinstance(target, ast.Name) and target.id == "CAM_POS":
            call = node.value
            out["CAM_POS"] = ast.literal_eval(call.args[0])
        elif isinstance(target, ast.Tuple):
            values = ast.literal_eval(node.value)
            for elt, val in zip(target.elts, values):
                if isinstance(elt, ast.Name):
                    out[elt.id] = val
        elif isinstance(target, ast.Name):
            try:
                out[target.id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    return out


def errors(src, readme):
    errs = []
    v = parse_vision(src)
    if v.get("CAM_POS") != [-0.55, 0.0, 1.05]:
        errs.append(f"CAM_POS drifted: {v.get('CAM_POS')}")
    if (v.get("W"), v.get("H"), v.get("HFOV")) != (640, 480, 1.15):
        errs.append("W/H/HFOV drifted")
    if v.get("CUBE_TOP_Z") != 0.22 or v.get("CUBE_SIZE_M") != 0.040:
        errs.append("CUBE_TOP_Z/CUBE_SIZE_M drifted")
    for needle in ("(-0.55, 0, 1.05)", "640x480", "hfov 1.15",
                   "40 mm cubes", "cube-top\nz=0.22"):
        if needle not in readme and needle.replace("\n", " ") not in readme:
            errs.append(f"README calibration missing {needle!r}")
    for needle in ("(-0.55, 0, 1.05)", "640x480", "hfov 1.15 rad",
                   "40 mm cubes", "cube-top z=0.22"):
        if needle not in v["docstring"]:
            errs.append(f"vision docstring calibration missing {needle!r}")
    fx = (v["W"] / 2) / math.tan(v["HFOV"] / 2)
    m_per_px = (v["CAM_POS"][2] - v["CUBE_TOP_Z"]) / fx
    if abs(m_per_px * 1000 - 1.68) > 0.01:
        errs.append(f"derived mm/px {m_per_px * 1000:.3f} != ~1.68")
    cube_px = v["CUBE_SIZE_M"] / m_per_px
    if abs(cube_px - 24) > 0.5:
        errs.append(f"derived cube-top px {cube_px:.2f} != ~24")
    if "1.68 mm/px" not in src or "~24 px" not in src:
        errs.append("documented ~1.68 mm/px / ~24 px scale missing")
    ranges = v.get("HSV_RANGES") or {}
    if set(ranges) != {"red", "green", "blue"}:
        errs.append(f"HSV colour set drifted: {sorted(ranges)}")
    if len(ranges.get("red", [])) != 2:
        errs.append("red HSV wrap must be two ranges")
    if len(ranges.get("green", [])) != 1 or len(ranges.get("blue", [])) != 1:
        errs.append("green/blue HSV must be one range each")
    if "HSV" not in v["docstring"] or "HSV colour blobs" not in readme:
        errs.append("HSV wording missing in docstring/README")
    return errs


class VisionCalibrationContract(unittest.TestCase):
    def setUp(self):
        self.src = VISION.read_text()
        self.readme = README.read_text()

    def test_vision_calibration_contract(self):
        self.assertEqual(errors(self.src, self.readme), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.src.replace("640, 480, 1.15", "640, 480, 1.30"),
                               self.readme))
        self.assertTrue(errors(self.src.replace("[-0.55, 0.0, 1.05]", "[-0.45, 0.0, 1.05]"),
                               self.readme))
        self.assertTrue(errors(self.src.replace("CUBE_TOP_Z = 0.22", "CUBE_TOP_Z = 0.26"),
                               self.readme))


if __name__ == "__main__":
    unittest.main()
