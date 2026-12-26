"""Static XML contract legacy pickplace DeltaFixed (#462)."""
import unittest, xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "pickplace" / "models" / "DeltaFixed"
DESCRIPTION = ("Delta robot built from the STEP assembly (Delta X 1.STEP): "
               "meshes tessellated from STEP solids (static frame/MainBox/"
               "gearboxes/steppers, Outer Arms, OuterArm1 rods, MovingBase), "
               "anchors measured from the STEP, 3 actuated revolute joints, "
               "6 universal-jointed forearm rods.")
LINKS = ["base_link", "upperarm_1", "forearm_1_1", "forearm_1_2",
         "upperarm_2", "forearm_2_1", "forearm_2_2", "upperarm_3",
         "forearm_3_1", "forearm_3_2", "end_effector"]
VISUALS = ["static_mesh", "arm_mesh", "rod_mesh", "rod_mesh", "arm_mesh",
           "rod_mesh", "rod_mesh", "arm_mesh", "rod_mesh", "rod_mesh",
           "effector_mesh"]
MESHES = [f"model://DeltaFixed/meshes/{n}.obj" for n in
          ["static", "arm_1", "rod_1_1", "rod_1_2", "arm_2", "rod_2_1",
           "rod_2_2", "arm_3", "rod_3_1", "rod_3_2", "effector"]]
JOINTS = [("base_fixed", "fixed", "world", "base_link"),
          ("motor_1", "revolute", "base_link", "upperarm_1"),
          ("elbow_universal_1_1", "universal", "upperarm_1", "forearm_1_1"),
          ("effector_universal_1_1", "universal", "forearm_1_1",
           "end_effector"),
          ("elbow_universal_1_2", "universal", "upperarm_1", "forearm_1_2"),
          ("effector_universal_1_2", "universal", "forearm_1_2",
           "end_effector"),
          ("motor_2", "revolute", "base_link", "upperarm_2"),
          ("elbow_universal_2_1", "universal", "upperarm_2", "forearm_2_1"),
          ("effector_universal_2_1", "universal", "forearm_2_1",
           "end_effector"),
          ("elbow_universal_2_2", "universal", "upperarm_2", "forearm_2_2"),
          ("effector_universal_2_2", "universal", "forearm_2_2",
           "end_effector"),
          ("motor_3", "revolute", "base_link", "upperarm_3"),
          ("elbow_universal_3_1", "universal", "upperarm_3", "forearm_3_1"),
          ("effector_universal_3_1", "universal", "forearm_3_1",
           "end_effector"),
          ("elbow_universal_3_2", "universal", "upperarm_3", "forearm_3_2"),
          ("effector_universal_3_2", "universal", "forearm_3_2",
           "end_effector")]
PLUGINS = [("gz-sim-joint-position-controller-system",
            "gz::sim::systems::JointPositionController"),
           ("gz-sim-joint-position-controller-system",
            "gz::sim::systems::JointPositionController"),
           ("gz-sim-joint-position-controller-system",
            "gz::sim::systems::JointPositionController"),
           ("gz-sim-pose-publisher-system",
            "gz::sim::systems::PosePublisher"),
           ("gz-sim-joint-state-publisher-system",
            "gz::sim::systems::JointStatePublisher")]


def t(el, path):
    n = el.find(path) if el is not None else None
    return None if n is None else (n.text or "").strip()


def errors(config_text, sdf_text):
    errs = []
    def chk(label, got, want):
        if got != want:
            errs.append(f"{label}: {got!r} != {want!r}")
    try:
        cfg = ET.fromstring(config_text)
        root = ET.fromstring(sdf_text)
    except ET.ParseError as e:
        return [f"xml parse: {e}"]
    chk("config name", t(cfg, "name"), "DeltaFixed")
    chk("config version", t(cfg, "version"), "3.0.0")
    sdf_el = cfg.find("sdf")
    chk("config sdf", (sdf_el.get("version"), t(cfg, "sdf")),
        ("1.10", "model.sdf"))
    chk("author", t(cfg, "author/name"), "Dash — Squad 1 Leader")
    chk("description exact", t(cfg, "description"), DESCRIPTION)
    chk("root version", root.get("version"), "1.10")
    models = root.findall("model"); chk("models", len(models), 1)
    if not models:
        return errs
    m = models[0]
    chk("model", m.get("name"), "DeltaFixed")
    chk("self_collide", t(m, "self_collide"), "false")
    links = m.findall("link")
    chk("links", [l.get("name") for l in links], LINKS)
    chk("visual counts", [len(l.findall("visual")) for l in links],
        [1] * 11)
    chk("visuals", [(l.find("visual").get("name")
                     if l.find("visual") is not None else None)
                    for l in links], VISUALS)
    chk("meshes", [t(l, "visual/geometry/mesh/uri") for l in links], MESHES)
    chk("scales", [t(l, "visual/geometry/mesh/scale") for l in links],
        ["0.001 0.001 0.001"] * 11)
    chk("collisions", len(m.findall(".//collision")), 0)
    chk("sensors", len(m.findall(".//sensor")), 0)
    chk("includes", len(m.findall(".//include")), 0)
    chk("joints", [(j.get("name"), j.get("type"), t(j, "parent"),
                    t(j, "child")) for j in m.findall("joint")], JOINTS)
    plugins = m.findall("plugin")
    chk("plugins", [(p.get("filename"), p.get("name")) for p in plugins],
        PLUGINS)
    if len(plugins) == 5:
        for i in range(3):
            chk(f"controller{i} joint", t(plugins[i], "joint_name"),
                f"motor_{i + 1}")
            chk(f"controller{i} topic", t(plugins[i], "topic"),
                f"/delta/motor_{i + 1}/cmd_pos")
        chk("pose publisher",
            (t(plugins[3], "publish_link_pose"),
             t(plugins[3], "publish_model_pose")), ("true", "true"))
        chk("joint state joints",
            [n.text.strip() for n in plugins[4].findall("joint_name")],
            ["motor_1", "motor_2", "motor_3"])
    return errs


class LegacyDeltaFixed(unittest.TestCase):
    def setUp(self):
        self.cfg = (BASE / "model.config").read_text()
        self.sdf = (BASE / "model.sdf").read_text()

    def test_contract(self):
        self.assertEqual(errors(self.cfg, self.sdf), [])

    def test_mutations_fail(self):
        for old, new in [("<version>3.0.0</version>",
                          "<version>3.0.1</version>"),
                         ('<sdf version="1.10">', '<sdf version="1.9">')]:
            self.assertTrue(errors(self.cfg.replace(old, new, 1), self.sdf))
        for claim in [" Dynamics measured and verified.",
                      " Verified dynamics.",
                      " Measured performance confirmed.",
                      " Simulation verified."]:
            self.assertTrue(errors(
                self.cfg.replace("</description>",
                                 claim + "</description>", 1), self.sdf))
        for old, new in [
                ('<sdf version="1.10">', '<sdf version="1.9">'),
                ("<self_collide>false</self_collide>",
                 "<self_collide>true</self_collide>"),
                ('<link name="base_link">', '<link name="base">'),
                ("meshes/static.obj", "meshes/static.stl"),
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
        for extra in ["<collision name='c'/>", "<sensor name='s'/>",
                      "<link name='extra'/>",
                      "<plugin filename='x' name='y'/>"]:
            self.assertTrue(errors(self.cfg, self.sdf.replace(
                "</model>", extra + "</model>")), extra)


if __name__ == "__main__":
    unittest.main()
