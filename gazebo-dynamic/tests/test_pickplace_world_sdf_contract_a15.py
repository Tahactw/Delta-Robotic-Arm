"""Static XML contract gazebo-dynamic/worlds/pickplace.sdf (#458)."""
import unittest, xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SDF = ROOT / "gazebo-dynamic" / "worlds" / "pickplace.sdf"
MODELS = ["ground", "studio", "conveyor", "rail-1", "rail1", "box_red",
          "box_green", "box_blue", "sort_table", "delta_robot",
          "cube_0_red", "cube_1_green", "cube_2_blue", "cube_3_red",
          "cube_4_green", "cube_5_blue", "main_cam", "vision_cam",
          "closeup_cam"]
PLUGINS = [("gz-sim-physics-system", "gz::sim::systems::Physics"),
           ("gz-sim-sensors-system", "gz::sim::systems::Sensors"),
           ("gz-sim-scene-broadcaster-system",
            "gz::sim::systems::SceneBroadcaster"),
           ("gz-sim-user-commands-system", "gz::sim::systems::UserCommands"),
           ("gz-sim-track-controller-system",
            "gz::sim::systems::TrackController"),
           ("libDeltaControl.so", "DeltaControl")]
LIGHTS = [("sun", "directional", "0.5 -0.5 2 0 0.6 0.8",
           "0.80 0.78 0.74 1", "0.08 0.08 0.08 1", "true"),
          ("fill", "directional", "-0.5 0.5 2 0 -0.5 -2.2",
           "0.34 0.36 0.40 1", None, "true"),
          ("rim", "directional", "-0.8 -0.8 1.6 0 -0.9 -0.8",
           "0.25 0.25 0.25 1", None, "false")]
CAMERAS = [("/main_cam", "30", "1.15", "1280", "720", "0.05", "5"),
           ("/vision_cam", "20", "1.15", "640", "480", "0.05", "5"),
           ("/closeup_cam", "30", "0.85", "640", "480", "0.03", "5")]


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
    chk("version", root.get("version"), "1.9")
    worlds = root.findall("world"); chk("worlds", len(worlds), 1)
    if not worlds:
        return errs
    w = worlds[0]; chk("world", w.get("name"), "delta_world")
    ph = w.find("physics")
    chk("physics", (ph.get("name"), ph.get("type")), ("dart", "dart"))
    chk("step", t(ph, "max_step_size"), "0.001")
    chk("rtf", t(ph, "real_time_factor"), "1.0")
    chk("plugins", [(p.get("filename"), p.get("name"))
                    for p in w.findall(".//plugin")], PLUGINS)
    sensors_plugin = w.findall("plugin")
    if len(sensors_plugin) >= 2:
        chk("render", t(sensors_plugin[1], "render_engine"), "ogre2")
    sc = w.find("scene")
    chk("scene", (t(sc, "ambient"), t(sc, "background"), t(sc, "grid")),
        ("0.72 0.72 0.72 1", "0.97 0.97 0.98 1", "false"))
    chk("lights", [(li.get("name"), li.get("type"), t(li, "pose"),
                    t(li, "diffuse"), t(li, "specular"),
                    t(li, "cast_shadows")) for li in w.findall("light")],
        LIGHTS)
    chk("models", [m.get("name") for m in w.findall("model")], MODELS)
    chk("links", len(w.findall(".//link")), 31)
    chk("joints", len(w.findall(".//joint")), 12)
    chk("includes", len(w.findall(".//include")), 0)
    chk("gui", len(w.findall(".//gui")), 0)
    chk("sensors", [(t(s, "topic"), t(s, "update_rate"),
                     t(s, "camera/horizontal_fov"),
                     t(s, "camera/image/width"),
                     t(s, "camera/image/height"),
                     t(s, "camera/clip/near"), t(s, "camera/clip/far"))
                    for s in w.findall(".//sensor")], CAMERAS)
    g = w.find("model[@name='ground']")
    for kind in ["collision", "visual"]:
        chk(f"ground {kind} normal",
            t(g, f"link/{kind}/geometry/plane/normal"), "0 0 1")
        chk(f"ground {kind} size",
            t(g, f"link/{kind}/geometry/plane/size"), "4 4")
    return errs


class PickplaceWorld(unittest.TestCase):
    def setUp(self):
        self.text = SDF.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for old, new in [
                ('<sdf version="1.9">', '<sdf version="1.10">'),
                ('<world name="delta_world">', '<world name="other">'),
                ('type="dart"', 'type="bullet"'),
                ("<max_step_size>0.001</max_step_size>",
                 "<max_step_size>0.002</max_step_size>"),
                ("gz-sim-sensors-system", "gz-sim-other-system"),
                ("<render_engine>ogre2</render_engine>",
                 "<render_engine>ogre</render_engine>"),
                ("<pose>0.5 -0.5 2 0 0.6 0.8</pose>",
                 "<pose>0 0 2 0 0 0</pose>"),
                ('<model name="ground">', '<model name="floor">'),
                ("<topic>/main_cam</topic>", "<topic>/other</topic>"),
                ("<horizontal_fov>1.15</horizontal_fov>",
                 "<horizontal_fov>1.0</horizontal_fov>"),
                ("<width>1280</width>", "<width>640</width>"),
                ("<update_rate>30</update_rate>",
                 "<update_rate>10</update_rate>"),
                ("<size>4 4</size>", "<size>5 5</size>")]:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        # reorder plugins: swap first two filenames
        swapped = (self.text.replace("gz-sim-physics-system", "TMP")
                   .replace("gz-sim-sensors-system", "gz-sim-physics-system")
                   .replace("TMP", "gz-sim-sensors-system"))
        self.assertTrue(errors(swapped))
        self.assertTrue(errors(self.text.replace(
            "</world>", "<include><uri>model://X</uri></include></world>")))
        self.assertTrue(errors(self.text.replace(
            "</world>", "<model name='extra'/></world>")))


if __name__ == "__main__":
    unittest.main()
