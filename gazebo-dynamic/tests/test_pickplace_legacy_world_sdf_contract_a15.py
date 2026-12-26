"""Static XML contract legacy pickplace/worlds/pickplace.sdf (#460)."""
import unittest, xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SDF = ROOT / "pickplace" / "worlds" / "pickplace.sdf"
MODELS = (["floor", "table", "belt", "rail_-1"]
          + [f"leg_-1_{x}" for x in
             ["-1.5", "-1.1", "-0.7", "-0.3", "0.1", "0.5", "0.85"]]
          + ["rail_1"]
          + [f"leg_1_{x}" for x in
             ["-1.5", "-1.1", "-0.7", "-0.3", "0.1", "0.5", "0.85"]]
          + [f"roller_{i}" for i in range(41)]
          + ["belt_motor", "guide_-1", "guide_1", "box_red", "box_green",
             "box_blue", "base_link", "upperarm_1", "forearm_1_1",
             "forearm_1_2", "upperarm_2", "forearm_2_1", "forearm_2_2",
             "upperarm_3", "forearm_3_1", "forearm_3_2", "end_effector",
             "cube_0_red", "cube_1_blue", "cube_2_green", "cube_3_green",
             "cube_4_red", "cube_5_blue", "main_camera", "vision_camera"])
PLUGINS = [("libPickPlace.so", "PickPlace"),
           ("gz-sim-physics-system", "gz::sim::systems::Physics"),
           ("gz-sim-user-commands-system", "gz::sim::systems::UserCommands"),
           ("gz-sim-scene-broadcaster-system",
            "gz::sim::systems::SceneBroadcaster"),
           ("gz-sim-sensors-system", "gz::sim::systems::Sensors"),
           ("gz-sim-apply-link-wrench-system",
            "gz::sim::systems::ApplyLinkWrench"),
           ("gz-sim-apply-joint-force-system",
            "gz::sim::systems::ApplyJointForce"),
           ("gz-sim-track-controller-system",
            "gz::sim::systems::TrackController")]
LIGHTS = [("sun", "directional", "0.6 -0.8 1.6 0 0.55 0.6",
           "1 1 1 1", "0.25 0.25 0.25 1", "true"),
          ("fill", "point", "-0.7 0.7 0.9 0 0 0",
           "0.5 0.52 0.55 1", None, "false")]
CAMERAS = [("main_cam", "/delta/main_camera", "30", "0.95", "1280", "720",
            "0.05", "10"),
           ("vision_cam", "/delta/vision_camera", "20", "0.75", "480",
            "360", "0.05", "10")]


def t(el, path):
    n = el.find(path) if el is not None else None
    return None if n is None else (n.text or "").strip()


def errors(text):
    errs = []
    def chk(label, got, want):
        if got != want:
            errs.append(f"{label}: {got!r} != {want!r}")
    try:
        root = ET.fromstring(text)
    except ET.ParseError as e:
        return [f"xml parse: {e}"]
    chk("version", root.get("version"), "1.10")
    worlds = root.findall("world"); chk("worlds", len(worlds), 1)
    if not worlds:
        return errs
    w = worlds[0]; chk("world", w.get("name"), "pickplace")
    ph = w.find("physics")
    chk("physics", (ph.get("name"), ph.get("type")), ("default", "bullet"))
    chk("step", t(ph, "max_step_size"), "0.004")
    chk("rtf", t(ph, "real_time_factor"), "0")
    chk("solver", (t(ph, "bullet/solver/type"),
                   t(ph, "bullet/solver/iters"),
                   t(ph, "bullet/solver/sor")),
        ("sequential_impulse", "80", "1.0"))
    chk("constraints",
        tuple(t(ph, f"bullet/constraints/{k}") for k in
              ["cfm", "erp", "contact_surface_layer", "split_impulse",
               "split_impulse_penetration_threshold"]),
        ("0.0001", "0.2", "0.001", "true", "-0.01"))
    chk("plugins", [(p.get("filename"), p.get("name"))
                    for p in w.findall(".//plugin")], PLUGINS)
    sc = w.find("scene")
    chk("scene", (t(sc, "ambient"), t(sc, "background"), t(sc, "shadows")),
        ("0.55 0.57 0.60 1", "0.78 0.83 0.89 1", "true"))
    chk("lights", [(li.get("name"), li.get("type"), t(li, "pose"),
                    t(li, "diffuse"), t(li, "specular"),
                    t(li, "cast_shadows")) for li in w.findall("light")],
        LIGHTS)
    chk("models", [m.get("name") for m in w.findall("model")], MODELS)
    chk("links", len(w.findall(".//link")), 86)
    chk("joints", len(w.findall(".//joint")), 0)
    chk("includes", len(w.findall(".//include")), 0)
    chk("cameras", [(s.get("name"), t(s, "topic"), t(s, "update_rate"),
                     t(s, "camera/horizontal_fov"),
                     t(s, "camera/image/width"),
                     t(s, "camera/image/height"),
                     t(s, "camera/clip/near"), t(s, "camera/clip/far"))
                    for s in w.findall(".//sensor")], CAMERAS)
    low = text.lower()
    for phrase in ["canonical", "live world", "current world"]:
        if phrase in low:
            errs.append(f"upgrade claim: {phrase}")
    return errs


class LegacyWorld(unittest.TestCase):
    def setUp(self):
        self.text = SDF.read_text()

    def test_contract(self):
        self.assertEqual(len(MODELS), 85)
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for old, new in [
                ('<sdf version="1.10">', '<sdf version="1.9">'),
                ('<world name="pickplace">', '<world name="other">'),
                ("<max_step_size>0.004</max_step_size>",
                 "<max_step_size>0.001</max_step_size>"),
                ("<real_time_factor>0</real_time_factor>",
                 "<real_time_factor>1.0</real_time_factor>"),
                ("<iters>80</iters>", "<iters>200</iters>"),
                ("<sor>1.0</sor>", "<sor>1.3</sor>"),
                ("gz-sim-sensors-system", "gz-sim-other-system"),
                ("<shadows>true</shadows>", "<shadows>false</shadows>"),
                ('<light name="fill" type="point">',
                 '<light name="fill" type="directional">'),
                ('<model name="roller_40">', '<model name="roller_41">'),
                ("<topic>/delta/main_camera</topic>",
                 "<topic>/other</topic>"),
                ("<update_rate>30</update_rate>",
                 "<update_rate>10</update_rate>"),
                ("<horizontal_fov>0.95</horizontal_fov>",
                 "<horizontal_fov>1.0</horizontal_fov>"),
                ("<width>1280</width>", "<width>640</width>"),
                ("<far>10</far>", "<far>5</far>")]:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        swapped = (self.text.replace("gz-sim-physics-system", "TMP")
                   .replace("gz-sim-user-commands-system",
                            "gz-sim-physics-system")
                   .replace("TMP", "gz-sim-user-commands-system"))
        self.assertTrue(errors(swapped))
        for extra in ["<joint name='j' type='fixed'/>",
                      "<include><uri>model://X</uri></include>",
                      "<model name='extra'/>"]:
            self.assertTrue(errors(self.text.replace(
                "</world>", extra + "</world>")), extra)
        self.assertTrue(errors(self.text.replace(
            "</world>", "<!-- canonical --></world>")))


if __name__ == "__main__":
    unittest.main()
