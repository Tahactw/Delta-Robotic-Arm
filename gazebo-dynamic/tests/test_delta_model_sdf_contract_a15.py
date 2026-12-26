"""Static XML contract models/Delta (#464)."""
import unittest, xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "models" / "Delta"
LINKS = ['Forearm', 'Forearm', 'Forearm', 'Forearm', 'Forearm', 'Forearm', 'DummyLink', 'Upperarm', 'EndEffector', 'Shaft', 'Upperarm-2', 'Shaft', 'Upperarm-3', 'Shaft', 'DummyLink', 'DummyLink', 'DummyLink', 'DummyLink', 'DummyLink', 'DummyLink', 'DummyLink']
URIS = ['model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/Forearm.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/Upperarm.stl', 'model://Delta/meshes/Upperarm.stl', 'model://Delta/meshes/EndEffector.stl', 'model://Delta/meshes/EndEffector.stl', 'model://Delta/meshes/Shaft.stl', 'model://Delta/meshes/Shaft.stl', 'model://Delta/meshes/Upperarm-2.stl', 'model://Delta/meshes/Upperarm-2.stl', 'model://Delta/meshes/Shaft.stl', 'model://Delta/meshes/Shaft.stl', 'model://Delta/meshes/Upperarm-3.stl', 'model://Delta/meshes/Upperarm-3.stl', 'model://Delta/meshes/Shaft.stl', 'model://Delta/meshes/Shaft.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl', 'model://Delta/meshes/DummyLink.stl']
JOINTS = [('Upperarm-3_Revolute-29', 'revolute', 'Upperarm-3', 'DummyLink'), ('Forearm_Revolute-30', 'revolute', 'Forearm', 'DummyLink'), ('DummyLink_Revolute-31', 'revolute', 'DummyLink', 'DummyLink'), ('Upperarm-3_Revolute-32', 'revolute', 'Upperarm-3', 'DummyLink'), ('Forearm_Revolute-33', 'revolute', 'Forearm', 'DummyLink'), ('DummyLink_Revolute-34', 'revolute', 'DummyLink', 'DummyLink'), ('Upperarm-2_Revolute-35', 'revolute', 'Upperarm-2', 'DummyLink'), ('Forearm_Revolute-36', 'revolute', 'Forearm', 'DummyLink'), ('DummyLink_Revolute-37', 'revolute', 'DummyLink', 'DummyLink'), ('Upperarm-2_Revolute-38', 'revolute', 'Upperarm-2', 'DummyLink'), ('Forearm_Revolute-39', 'revolute', 'Forearm', 'DummyLink'), ('DummyLink_Revolute-40', 'revolute', 'DummyLink', 'DummyLink'), ('EndEffector_Revolute-43', 'revolute', 'EndEffector', 'DummyLink'), ('Forearm_Revolute-44', 'revolute', 'Forearm', 'DummyLink'), ('DummyLink_Revolute-45', 'revolute', 'DummyLink', 'DummyLink'), ('EndEffector_Revolute-49', 'revolute', 'EndEffector', 'DummyLink'), ('Forearm_Revolute-50', 'revolute', 'Forearm', 'DummyLink'), ('DummyLink_Revolute-51', 'revolute', 'DummyLink', 'DummyLink'), ('Shaft_Revolute-52', 'revolute', 'Shaft', 'Upperarm-2'), ('Upperarm-3_Revolute-53', 'revolute', 'Upperarm-3', 'Shaft'), ('Upperarm_Revolute-54', 'revolute', 'Upperarm', 'Shaft'), ('Forearm_Revolute-55', 'revolute', 'Forearm', 'DummyLink'), ('Upperarm_Revolute-56', 'revolute', 'Upperarm', 'DummyLink'), ('DummyLink_Revolute-57', 'revolute', 'DummyLink', 'DummyLink'), ('Forearm_Revolute-58', 'revolute', 'Forearm', 'DummyLink'), ('Upperarm_Revolute-59', 'revolute', 'Upperarm', 'DummyLink'), ('DummyLink_Revolute-60', 'revolute', 'DummyLink', 'DummyLink')]

def t(el, path):
    n = el.find(path) if el is not None else None
    return None if n is None else (n.text or "").strip()


def errors(cfg_text, sdf_text):
    errs = []
    def chk(label, got, want):
        if got != want:
            errs.append(f"{label}: {got!r} != {want!r}")
    try:
        cfg = ET.fromstring(cfg_text); root = ET.fromstring(sdf_text)
    except ET.ParseError as e:
        return [f"xml parse: {e}"]
    chk("config name", t(cfg, "name"), "Delta")
    chk("author", t(cfg, "author"), "ACDC4Robot")
    chk("config version", t(cfg, "version"), "1.0.0")
    sdf_el = cfg.find("sdf")
    chk("config sdf", (sdf_el.get("version"), t(cfg, "sdf")),
        ("1.7", "Delta.sdf"))
    chk("description exact", t(cfg, "description"),
        "Description about the robot model")
    chk("root version", root.get("version"), "1.7")
    models = root.findall("model"); chk("models", len(models), 1)
    if not models:
        return errs
    m = models[0]
    chk("model", m.get("name"), "Delta")
    chk("self_collide absent", m.find("self_collide"), None)
    chk("plugins", len(m.findall(".//plugin")), 0)
    chk("sensors", len(m.findall(".//sensor")), 0)
    chk("includes", len(m.findall(".//include")), 0)
    links = m.findall("link")
    chk("links", [l.get("name") for l in links], LINKS)
    chk("visual counts", [len(l.findall("visual")) for l in links], [1] * 21)
    chk("collision counts", [len(l.findall("collision")) for l in links],
        [1] * 21)
    chk("uris", [e.findtext("geometry/mesh/uri") for l in links
                 for k in ("visual", "collision") for e in l.findall(k)],
        URIS)
    chk("scales", [e.findtext("geometry/mesh/scale") for l in links
                   for k in ("visual", "collision") for e in l.findall(k)],
        ["0.001 0.001 0.001"] * 42)
    chk("joints", [(j.get("name"), j.get("type"), t(j, "parent"),
                    t(j, "child")) for j in m.findall("joint")], JOINTS)
    return errs


class DeltaModel(unittest.TestCase):
    def setUp(self):
        self.cfg = (BASE / "model.config").read_text()
        self.sdf = (BASE / "Delta.sdf").read_text()

    def test_contract(self):
        self.assertEqual(errors(self.cfg, self.sdf), [])

    def test_mutations_fail(self):
        for old, new in [("<name>Delta</name>", "<name>Other</name>"),
                         ("<version>1.0.0</version>",
                          "<version>1.0.1</version>"),
                         ('<sdf version="1.7">', '<sdf version="1.9">'),
                         ("ACDC4Robot", "Someone")]:
            self.assertTrue(errors(self.cfg.replace(old, new, 1), self.sdf))
        for claim in [" Dynamics measured and verified.",
                      " Verified dynamics.",
                      " Measured performance confirmed.",
                      " Simulation verified."]:
            self.assertTrue(errors(self.cfg.replace(
                "</description>", claim + "</description>", 1), self.sdf))
        for old, new in [('<sdf version="1.7">', '<sdf version="1.9">'),
                         ('<model name="Delta">', '<model name="Other">'),
                         ("meshes/Forearm.stl", "meshes/Forearm.obj"),
                         ("<scale>0.001 0.001 0.001</scale>",
                          "<scale>1 1 1</scale>"),
                         ('<link name="EndEffector">',
                          '<link name="Effector">'),
                         ('<joint name="Upperarm-3_Revolute-29" '
                          'type="revolute">',
                          '<joint name="Upperarm-3_Revolute-29" '
                          'type="fixed">'),
                         ('<joint name="Upperarm-3_Revolute-29"',
                          '<joint name="Renamed-29"')]:
            self.assertTrue(errors(self.cfg,
                                   self.sdf.replace(old, new, 1)), old)
        for extra in ["<self_collide>false</self_collide>",
                      "<plugin filename='x' name='y'/>",
                      "<sensor name='s'/>",
                      "<include><uri>model://X</uri></include>",
                      "<link name='extra'/>"]:
            self.assertTrue(errors(self.cfg, self.sdf.replace(
                "</model>", extra + "</model>")), extra)


if __name__ == "__main__":
    unittest.main()
