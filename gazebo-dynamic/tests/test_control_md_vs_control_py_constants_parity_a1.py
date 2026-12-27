"""CONTROL.md constants vs control.py constants pin (#1048, Agent 1).

Static only: read gazebo-dynamic/CONTROL.md as text and AST-parse
gazebo-dynamic/scripts/control.py; never import or execute control.py.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CONTROL_MD = ROOT / "gazebo-dynamic" / "CONTROL.md"
CONTROL_PY = ROOT / "gazebo-dynamic" / "scripts" / "control.py"


def _class(tree, name):
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == name:
            return node
    raise AssertionError(f"class {name} not found")


def _init_defaults(cls):
    for node in cls.body:
        if isinstance(node, ast.FunctionDef) and node.name == "__init__":
            args = [a.arg for a in node.args.args]
            defaults = [ast.unparse(d) for d in node.args.defaults]
            return args, defaults
    raise AssertionError("no __init__")


def _dataclass_fields(cls):
    out = {}
    for node in cls.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            out[node.target.id] = ast.unparse(node.value) if node.value else None
    return out


class ControlMdVsControlPyConstantsParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.md = CONTROL_MD.read_text(encoding="utf-8")
        cls.tree = ast.parse(CONTROL_PY.read_text(encoding="utf-8"))

    def test_torque_cap_agrees_at_1_40(self):
        # The one module-level constant in control.py, and CONTROL.md
        # states the same cap in both its header and PID sections.
        assigns = {
            n.targets[0].id: ast.literal_eval(n.value)
            for n in self.tree.body
            if isinstance(n, ast.Assign) and len(n.targets) == 1
            and isinstance(n.targets[0], ast.Name)
        }
        self.assertEqual(assigns, {"TORQUE_CAP_NM": 1.40})
        self.assertIn("The 1.40 N·m cap", self.md)
        self.assertIn("cap 1.40 N*m", self.md)
        # Both cap consumers default to that constant, not a copy.
        self.assertEqual(
            _init_defaults(_class(self.tree, "TorqueController")),
            (["self", "kp", "kd", "ki", "cap"], ["0.0", "TORQUE_CAP_NM"]))
        self.assertEqual(
            _dataclass_fields(_class(self.tree, "PhaseLogger"))["cap"],
            "TORQUE_CAP_NM")

    def test_feedforward_masses_agree_with_md(self):
        fields = _dataclass_fields(_class(self.tree, "FeedforwardParams"))
        self.assertEqual(fields, {
            "upper_arm_mass": "0.112",
            "upper_arm_com": "0.06495",
            "upper_arm_inertia": "0.0008",
            "rod_mass": "0.019",
            "effector_mass": "0.055",
            "payload_mass": "0.05",
            "l_upper": "0.1299",
            "gravity": "9.81",
        })
        # CONTROL.md quotes the same masses/geometry (upper 0.112 kg,
        # rods 0.019 kg, platform 0.055 kg, cube 0.05 kg, L1 0.1299 m);
        # COM/inertia/gravity defaults are code-only.
        for token in ("upper 0.112 kg", "rods 0.019 kg",
                      "platform 0.055 kg", "cube 0.05 kg", "L1 0.1299 m"):
            self.assertIn(token, self.md)
        self.assertAlmostEqual(float(fields["upper_arm_com"]),
                               float(fields["l_upper"]) / 2)

    def test_scurve_caps_are_md_and_caller_side_not_control_defaults(self):
        # CONTROL.md: amax = 4*vmax, jmax = 40*vmax. control.py itself
        # defines neither multiplier: SCurveProfile/PathSegment require
        # amax and jmax from the caller with no defaults.
        self.assertIn("`amax = 4·vmax`, `jmax = 40·vmax`", self.md)
        for name in ("SCurveProfile", "PathSegment"):
            args, defaults = _init_defaults(_class(self.tree, name))
            self.assertEqual(args[-3:], ["vmax", "amax", "jmax"], name)
            self.assertEqual(defaults, [], name)

    def test_backlash_and_drop_numbers(self):
        # CONTROL.md: 0.004 rad backlash deadband; 0.105 m bin, 6 mm
        # walls -> 0.099 m interior, 0.04 m cube, 51 mm centres,
        # release z 0.32 m. In control.py the deadband is a required
        # BacklashCompensator argument (no 0.004 default there), while
        # DropPlanner's unrelated margin defaults to 0.004.
        self.assertIn("0.004 rad backlash deadband", self.md)
        for token in ("0.105 m bin", "6 mm walls → 0.099 m",
                      "cube 0.04 m", "centres 51 mm apart",
                      "platform z 0.32 m"):
            self.assertIn(token, self.md)
        self.assertEqual(
            _init_defaults(_class(self.tree, "BacklashCompensator")),
            (["self", "deadband"], []))
        self.assertEqual(
            _init_defaults(_class(self.tree, "DropPlanner")),
            (["self", "centre", "interior", "cube_size", "release_z",
              "margin"], ["0.004"]))

    def test_pid_gains_are_md_only_not_control_defaults(self):
        # CONTROL.md PID section: kp=8.0, kd=0.55, ki=1.2, integral
        # clamp +/-0.03. TorqueController requires kp/kd and defaults
        # ki to 0.0 (PD); the compiled-controller gains and the
        # integral clamp do not live in control.py.
        self.assertIn("(kp=8.0, kd=0.55, ki=1.2, cap 1.40 N*m, "
                      "integral clamp +/-0.03)", self.md)
        self.assertIn("ki*0.03 = 0.036 N*m", self.md)
        args, defaults = _init_defaults(_class(self.tree, "TorqueController"))
        self.assertEqual(args, ["self", "kp", "kd", "ki", "cap"])
        self.assertEqual(defaults[0], "0.0")  # ki default, not 1.2

    def test_md_only_torque_figures_and_actuator_defaults(self):
        # Model-gravity/residual figures are documented, not constants
        # in control.py; ActuatorModel defaults are code-only (the
        # CONTROL.md realism section quotes no numbers for them).
        for token in ("0.143 N·m at q=0", "0.164 N·m with one",
                      "0.136 N·m", "0.30 N·m"):
            self.assertIn(token, self.md)
        self.assertEqual(
            _init_defaults(_class(self.tree, "ActuatorModel")),
            (["self", "tau_s", "rate_limit_rad_s", "deadband_rad",
              "quantization_rad", "delay_s"],
             ["0.03", "8.0", "0.001", "0.0005", "0.01"]))


if __name__ == "__main__":
    unittest.main()
