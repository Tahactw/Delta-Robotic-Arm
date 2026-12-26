"""Static XML contract for worlds/delta_world.sdf (#436). Parse only."""
import unittest, xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SDF = ROOT / "worlds" / "delta_world.sdf"


def t(el, path):
    n = el.find(path)
    return None if n is None else (n.text or "").strip()


def errors(text):
    errs = []
    try:
        root = ET.fromstring(text)
    except ET.ParseError as e:
        return [f"xml parse: {e}"]
    def chk(label, got, want):
        if got != want:
            errs.append(f"{label}: {got!r} != {want!r}")
    chk("root", root.tag, "sdf"); chk("version", root.get("version"), "1.10")
    worlds = root.findall("world"); chk("worlds", len(worlds), 1)
    if not worlds:
        return errs
    w = worlds[0]; chk("world name", w.get("name"), "delta_world")
    for c in ["Closed-loop delta: 12 universal joints over-constrain the",
              "Default SOR 1.3 (over-relaxation)",
              "SOR 1.0,", "more iterations and softer ERP settle it."]:
        if c not in text:
            errs.append(f"comment missing: {c}")
    ph = w.find("physics")
    chk("physics", (ph.get("name"), ph.get("type")), ("default", "bullet"))
    chk("step", t(ph, "max_step_size"), "0.001")
    chk("rtf", t(ph, "real_time_factor"), "1.0")
    chk("solver", t(ph, "bullet/solver/type"), "sequential_impulse")
    chk("iters", t(ph, "bullet/solver/iters"), "200")
    chk("sor", t(ph, "bullet/solver/sor"), "1.0")
    for k, v in [("cfm", "0.0001"), ("erp", "0.2"),
                 ("contact_surface_layer", "0.001"),
                 ("split_impulse", "true"),
                 ("split_impulse_penetration_threshold", "-0.01")]:
        chk(k, t(ph, f"bullet/constraints/{k}"), v)
    plugins = w.findall("plugin")
    chk("plugins", [(p.get("filename"), p.get("name")) for p in plugins], [
        ("gz-sim-physics-system", "gz::sim::systems::Physics"),
        ("gz-sim-user-commands-system", "gz::sim::systems::UserCommands"),
        ("gz-sim-scene-broadcaster-system", "gz::sim::systems::SceneBroadcaster"),
        ("gz-sim-sensors-system", "gz::sim::systems::Sensors")])
    if len(plugins) == 4:
        chk("engine", t(plugins[0], "engine/filename"),
            "gz-physics-bullet-plugin")
        chk("render", t(plugins[3], "render_engine"), "ogre2")
    sc = w.find("scene")
    chk("ambient", t(sc, "ambient"), "0.65 0.65 0.68 1")
    chk("background", t(sc, "background"), "0.80 0.84 0.89 1")
    chk("shadows", t(sc, "shadows"), "true")
    lights = w.findall("light"); chk("lights", len(lights), 1)
    if lights:
        li = lights[0]
        chk("light", (li.get("name"), li.get("type")), ("sun", "directional"))
        chk("light pose", t(li, "pose"), "0.5 -0.5 1.5 0 0.6 0")
        chk("diffuse", t(li, "diffuse"), "1 1 1 1")
        chk("specular", t(li, "specular"), "0.3 0.3 0.3 1")
        chk("cast", t(li, "cast_shadows"), "true")
    models = w.findall("model")
    chk("models", [m.get("name") for m in models],
        ["ground_plane", "camera_rig"])
    inc = w.findall("include"); chk("includes", len(inc), 1)
    if inc:
        chk("uri", t(inc[0], "uri"), "model://DeltaFixed")
    if len(models) == 2:
        g, cam = models
        chk("ground static", t(g, "static"), "true")
        chk("ground pose", t(g, "pose"), "0 0 -0.02 0 0 0")
        for kind in ["collision", "visual"]:
            chk(f"{kind} normal",
                t(g, f"link/{kind}/geometry/plane/normal"), "0 0 1")
            chk(f"{kind} size",
                t(g, f"link/{kind}/geometry/plane/size"), "4 4")
        chk("mat ambient", t(g, "link/visual/material/ambient"),
            "0.45 0.48 0.52 1")
        chk("mat diffuse", t(g, "link/visual/material/diffuse"),
            "0.45 0.48 0.52 1")
        chk("cam static", t(cam, "static"), "true")
        chk("cam pose", t(cam, "pose"), "0.76 -0.20 0.44 0 0.30 2.880")
        sensors = cam.findall(".//sensor"); chk("sensors", len(sensors), 1)
        if sensors:
            s = sensors[0]
            chk("sensor", (s.get("name"), s.get("type")),
                ("delta_camera", "camera"))
            chk("topic", t(s, "topic"), "/delta/camera")
            chk("rate", t(s, "update_rate"), "30")
            chk("fov", t(s, "camera/horizontal_fov"), "0.85")
            chk("image", (t(s, "camera/image/width"),
                          t(s, "camera/image/height")), ("960", "720"))
            chk("clip", (t(s, "camera/clip/near"),
                         t(s, "camera/clip/far")), ("0.05", "10"))
    chk("all sensors", len(w.findall(".//sensor")), 1)
    return errs


class DeltaWorldSdf(unittest.TestCase):
    def setUp(self):
        self.text = SDF.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for old, new in [
                ("<sor>1.0</sor>", "<sor>1.3</sor>"),
                ("<max_step_size>0.001</max_step_size>",
                 "<max_step_size>0.002</max_step_size>"),
                ("gz-sim-sensors-system", "gz-sim-other-system"),
                ("<uri>model://DeltaFixed</uri>", "<uri>model://Other</uri>"),
                ("<topic>/delta/camera</topic>", "<topic>/other</topic>"),
                ("<horizontal_fov>0.85</horizontal_fov>",
                 "<horizontal_fov>1.0</horizontal_fov>"),
                ("<width>960</width>", "<width>640</width>"),
                ("<size>4 4</size>", "<size>5 5</size>"),
                ("<pose>0 0 -0.02 0 0 0</pose>", "<pose>0 0 0 0 0 0</pose>"),
                ("<shadows>true</shadows>", "<shadows>false</shadows>"),
                ("<render_engine>ogre2</render_engine>",
                 "<render_engine>ogre</render_engine>")]:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        self.assertTrue(errors(self.text.replace(
            '<plugin filename="gz-sim-user-commands-system" '
            'name="gz::sim::systems::UserCommands"/>', "")))


if __name__ == "__main__":
    unittest.main()
