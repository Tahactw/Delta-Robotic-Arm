"""vision.py camera/topic names vs pickplace.sdf cameras pin (#1050).

Static only: AST-parse gazebo-dynamic/scripts/vision.py and parse
gazebo-dynamic/worlds/pickplace.sdf as XML; never import or execute
vision.py. Pins current agreement/divergence exactly.
"""
import ast
import math
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VISION_PY = ROOT / "gazebo-dynamic" / "scripts" / "vision.py"
WORLD_SDF = ROOT / "gazebo-dynamic" / "worlds" / "pickplace.sdf"


def _cameras():
    """{model_name: {...}} for every camera sensor in the world."""
    out = {}
    for model in ET.parse(WORLD_SDF).getroot().iter("model"):
        for sensor in model.iter("sensor"):
            if sensor.get("type") != "camera":
                continue
            cam = sensor.find("camera")
            out[model.get("name")] = {
                "pose": [float(v) for v in model.findtext("pose").split()],
                "sensor": sensor.get("name"),
                "hfov": float(cam.findtext("horizontal_fov")),
                "width": int(cam.findtext("image/width")),
                "height": int(cam.findtext("image/height")),
                "topic": sensor.findtext("topic"),
                "update_rate": int(sensor.findtext("update_rate")),
            }
    return out


class VisionCameraVsPickplaceSdfParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.vision_text = VISION_PY.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.vision_text)
        cls.cameras = _cameras()

    def _module_assigns(self):
        out = {}
        for node in self.tree.body:
            if isinstance(node, ast.Assign) and len(node.targets) == 1:
                target = node.targets[0]
                if isinstance(target, ast.Name):
                    out[target.id] = ast.unparse(node.value)
                elif isinstance(target, ast.Tuple):
                    for elt, value in zip(target.elts, node.value.elts):
                        out[elt.id] = ast.unparse(value)
        return out

    def test_sdf_camera_inventory(self):
        self.assertEqual(self.cameras, {
            "main_cam": {
                "pose": [1.05, -0.72, 0.90, 0, 0.44, 2.54],
                "sensor": "cam", "hfov": 1.15, "width": 1280,
                "height": 720, "topic": "/main_cam", "update_rate": 30,
            },
            "vision_cam": {
                "pose": [-0.55, 0, 1.05, 0, 1.5708, 0],
                "sensor": "cam", "hfov": 1.15, "width": 640,
                "height": 480, "topic": "/vision_cam", "update_rate": 20,
            },
            "closeup_cam": {
                "pose": [0.42, -0.52, 0.52, 0, 0.62, 2.32],
                "sensor": "cam", "hfov": 0.85, "width": 640,
                "height": 480, "topic": "/closeup_cam", "update_rate": 30,
            },
        })
        # Every camera sensor shares the name "cam"; models/topics differ.
        self.assertEqual({c["sensor"] for c in self.cameras.values()}, {"cam"})
        self.assertEqual(
            {name: c["topic"] for name, c in self.cameras.items()},
            {name: f"/{name}" for name in self.cameras})

    def test_vision_constants_match_vision_cam_exactly(self):
        assigns = self._module_assigns()
        self.assertEqual(assigns["CAM_POS"], "np.array([-0.55, 0.0, 1.05])")
        self.assertEqual(
            (assigns["W"], assigns["H"], assigns["HFOV"]),
            ("640", "480", "1.15"))
        self.assertEqual(assigns["CUBE_TOP_Z"], "0.22")
        self.assertEqual(assigns["CUBE_SIZE_M"], "0.04")
        cam = self.cameras["vision_cam"]
        self.assertEqual(cam["pose"][:3], [-0.55, 0, 1.05])
        self.assertAlmostEqual(cam["pose"][4], math.pi / 2, places=3)
        self.assertEqual((cam["width"], cam["height"], cam["hfov"]),
                         (640, 480, 1.15))
        # vision.py's own docstring states the same camera.
        self.assertIn("pose (-0.55, 0, 1.05), pitch 90 deg",
                      self.vision_text)
        self.assertIn("640x480, hfov 1.15 rad", self.vision_text)

    def test_other_cameras_diverge_from_vision_constants(self):
        # main_cam shares hfov 1.15 but is 1280x720 elsewhere;
        # closeup_cam shares 640x480 but hfov 0.85 elsewhere. Neither
        # is the overhead camera vision.py is calibrated for.
        main, closeup = self.cameras["main_cam"], self.cameras["closeup_cam"]
        self.assertEqual(main["hfov"], 1.15)
        self.assertNotEqual((main["width"], main["height"]), (640, 480))
        self.assertEqual((closeup["width"], closeup["height"]), (640, 480))
        self.assertNotEqual(closeup["hfov"], 1.15)
        for cam in (main, closeup):
            self.assertNotEqual(cam["pose"][:3], [-0.55, 0, 1.05])

    def test_vision_py_names_no_camera_topic_or_model(self):
        # Topic/model wiring lives outside vision.py: it contains none
        # of the SDF topic strings or camera model names, so renaming
        # a topic in the world would not be caught by vision.py alone.
        strings = {n.value for n in ast.walk(self.tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, str)}
        for name, cam in self.cameras.items():
            self.assertNotIn(cam["topic"], strings)
            self.assertNotIn(name, strings)
            self.assertNotIn(cam["topic"], self.vision_text)


if __name__ == "__main__":
    unittest.main()
