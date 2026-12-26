"""Static XML contract DeltaFixed model.config/model.sdf (#438)."""
import unittest, xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "models" / "DeltaFixed" / "model.config"
SDF = ROOT / "models" / "DeltaFixed" / "model.sdf"
LINKS = ["base_link", "upperarm_1", "forearm_1_1", "forearm_1_2",
         "upperarm_2", "forearm_2_1", "forearm_2_2", "upperarm_3",
         "forearm_3_1", "forearm_3_2", "end_effector"]
MESHES = ["static", "arm_1", "rod_1_1", "rod_1_2", "arm_2", "rod_2_1",
          "rod_2_2", "arm_3", "rod_3_1", "rod_3_2", "effector"]
JOINTS = [("base_fixed", "fixed", "world", "base_link")]
for n in (1, 2, 3):
    JOINTS.append((f"motor_{n}", "revolute", "base_link", f"upperarm_{n}"))
    for r in (1, 2):
        JOINTS.append((f"elbow_universal_{n}_{r}", "universal",
                       f"upperarm_{n}", f"forearm_{n}_{r}"))
        JOINTS.append((f"effector_universal_{n}_{r}", "universal",
                       f"forearm_{n}_{r}", "end_effector"))


def t(el, path):
    n = el.find(path)
    return None if n is None else (n.text or "").strip()


def errors(cfg_text, sdf_text):
    errs = []
    def chk(label, got, want):
        if got != want:
            errs.append(f"{label}: {got!r} != {want!r}")
    try:
        cfg, root = ET.fromstring(cfg_text), ET.fromstring(sdf_text)
    except ET.ParseError as e:
        return [f"xml parse: {e}"]
    chk("config name", t(cfg, "name"), "DeltaFixed")
    chk("config version", t(cfg, "version"), "3.0.0")
    sdf_el = cfg.find("sdf")
    chk("config sdf", (sdf_el.get("version"), t(cfg, "sdf")),
        ("1.10", "model.sdf"))
    chk("author", t(cfg, "author/name"), "Dash — Squad 1 Leader")
    chk("description", t(cfg, "description"),
        "Delta robot built from the STEP assembly (Delta X 1.STEP): "
        "meshes tessellated from STEP solids (static frame/MainBox/"
        "gearboxes/steppers, Outer Arms, OuterArm1 rods, MovingBase), "
        "anchors measured from the STEP, 3 actuated revolute joints, "
        "6 universal-jointed forearm rods.")
    chk("sdf version", root.get("version"), "1.10")
    models = root.findall("model"); chk("models", len(models), 1)
    if not models:
        return errs
    m = models[0]
    chk("model", m.get("name"), "DeltaFixed")
    chk("self_collide", t(m, "self_collide"), "false")
    links = m.findall("link")
    chk("links", [l.get("name") for l in links], LINKS)
    chk("meshes", [t(l, "visual/geometry/mesh/uri") for l in links],
        [f"model://DeltaFixed/meshes/{x}.stl" for x in MESHES])
    chk("scales", [t(l, "visual/geometry/mesh/scale") for l in links],
        ["0.001 0.001 0.001"] * 11)
    chk("visuals", [len(l.findall("visual")) for l in links], [1] * 11)
    chk("collisions", len(m.findall(".//collision")), 0)
    chk("sensors", len(m.findall(".//sensor")), 0)
    chk("joints", [(j.get("name"), j.get("type"), t(j, "parent"),
                    t(j, "child")) for j in m.findall("joint")], JOINTS)
    plugins = m.findall("plugin")
    chk("plugins", [(p.get("filename"), p.get("name")) for p in plugins],
        [("gz-sim-joint-position-controller-system",
          "gz::sim::systems::JointPositionController")] * 3 +
        [("gz-sim-pose-publisher-system", "gz::sim::systems::PosePublisher"),
         ("gz-sim-joint-state-publisher-system",
          "gz::sim::systems::JointStatePublisher")])
    if len(plugins) == 5:
        for i, n in enumerate((1, 2, 3)):
            chk(f"plugin joint {n}", t(plugins[i], "joint_name"),
                f"motor_{n}")
            chk(f"plugin topic {n}", t(plugins[i], "topic"),
                f"/delta/motor_{n}/cmd_pos")
        chk("publish_link", t(plugins[3], "publish_link_pose"), "true")
        chk("publish_model", t(plugins[3], "publish_model_pose"), "true")
        chk("state joints",
            [e.text.strip() for e in plugins[4].findall("joint_name")],
            ["motor_1", "motor_2", "motor_3"])
    return errs


class DeltaFixedModel(unittest.TestCase):
    def setUp(self):
        self.cfg, self.sdf = CONFIG.read_text(), SDF.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.cfg, self.sdf), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.cfg.replace("3.0.0", "3.0.1"), self.sdf))
        for mut in ["Dynamics measured and verified.", "Verified dynamics.",
                    "Measured performance confirmed.",
                    "Simulation verified."]:
            self.assertTrue(errors(self.cfg.replace(
                "</description>", f" {mut}</description>"), self.sdf), mut)
        for old, new in [
                ('<sdf version="1.10">', '<sdf version="1.9">'),
                ("<self_collide>false</self_collide>",
                 "<self_collide>true</self_collide>"),
                ('<link name="base_link">', '<link name="base">'),
                ("meshes/static.stl", "meshes/other.stl"),
                ("<scale>0.001 0.001 0.001</scale>",
                 "<scale>1 1 1</scale>"),
                ('<joint name="motor_1" type="revolute">',
                 '<joint name="motor_1" type="fixed">'),
                ("<parent>base_link</parent><child>upperarm_1</child>",
                 "<parent>upperarm_1</parent><child>base_link</child>"),
                ("gz-sim-pose-publisher-system", "gz-sim-other-system"),
                ("<joint_name>motor_1</joint_name>",
                 "<joint_name>motor_9</joint_name>"),
                ("<topic>/delta/motor_1/cmd_pos</topic>",
                 "<topic>/other</topic>")]:
            self.assertTrue(errors(self.cfg,
                                   self.sdf.replace(old, new, 1)), old)
        self.assertTrue(errors(self.cfg, self.sdf.replace(
            "</model>", "<link name='extra'/></model>")))
        self.assertTrue(errors(self.cfg, self.sdf.replace(
            "</link>", "<collision name='c'/></link>", 1)))
        self.assertTrue(errors(self.cfg, self.sdf.replace(
            "</link>", "<sensor name='s' type='camera'/></link>", 1)))


if __name__ == "__main__":
    unittest.main()
