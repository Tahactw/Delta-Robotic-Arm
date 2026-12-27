"""Cross-file gains/cap/clamp parity pin (#936, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/control.py and
gazebo-dynamic/scripts/pid_compare.py; never import or execute either.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"


def _tree(name):
    return ast.parse((SCRIPTS / name).read_text(encoding="utf-8"))


def _num(node):
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_num(node.operand)
    raise AssertionError(f"not a numeric constant: {ast.dump(node)}")


def _module_assigns(tree):
    out = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        if isinstance(target, ast.Tuple) and isinstance(node.value, ast.Tuple):
            for name, val in zip(target.elts, node.value.elts):
                try:
                    out[name.id] = _num(val)
                except AssertionError:
                    out[name.id] = val
        elif isinstance(target, ast.Name):
            try:
                out[target.id] = _num(node.value)
            except AssertionError:
                out[target.id] = node.value
    return out


def _function(tree, name, cls=None):
    body = tree.body
    if cls is not None:
        body = next(n.body for n in tree.body
                    if isinstance(n, ast.ClassDef) and n.name == cls)
    return next(n for n in body
                if isinstance(n, ast.FunctionDef) and n.name == name)


class ControlPidCompareParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.control_tree = _tree("control.py")
        cls.pid_tree = _tree("pid_compare.py")
        cls.control = _module_assigns(cls.control_tree)
        cls.pid = _module_assigns(cls.pid_tree)

    def test_pinned_gains_and_clamp_in_pid_compare(self):
        self.assertEqual(
            {k: self.pid[k] for k in ("KP", "KD", "KI_PID", "INTEGRAL_CLAMP")},
            {"KP": 8.0, "KD": 0.55, "KI_PID": 1.2, "INTEGRAL_CLAMP": 0.03},
        )

    def test_cap_is_single_sourced_from_control(self):
        # The 1.40 N*m cap lives in control.py; pid_compare imports it
        # rather than restating a literal, so the two cannot drift apart.
        self.assertEqual(self.control["TORQUE_CAP_NM"], 1.40)
        self.assertNotIn("TORQUE_CAP_NM", self.pid)
        imported = [alias.name for node in self.pid_tree.body
                    if isinstance(node, ast.ImportFrom)
                    and node.module == "control"
                    for alias in node.names]
        self.assertEqual(imported,
                         ["TorqueController", "FeedforwardParams",
                          "TORQUE_CAP_NM"])
        # run_step passes that imported cap explicitly.
        run_step = _function(self.pid_tree, "run_step")
        calls = [n for n in ast.walk(run_step)
                 if isinstance(n, ast.Call)
                 and isinstance(n.func, ast.Name)
                 and n.func.id == "TorqueController"]
        self.assertEqual(len(calls), 1)
        self.assertEqual([a.id for a in calls[0].args], ["KP", "KD"])
        keywords = {k.arg: k.value for k in calls[0].keywords}
        self.assertEqual(keywords["ki"].id, "ki")
        self.assertEqual(keywords["cap"].id, "TORQUE_CAP_NM")

    def test_controller_defaults_match_pd_side(self):
        # kp/kd are required (no defaults in control.py -- the 8/0.55
        # gains exist only in pid_compare); ki defaults to 0.0, the PD
        # side of the comparison, and cap defaults to the shared cap.
        init = _function(self.control_tree, "__init__", cls="TorqueController")
        args = init.args
        self.assertEqual([a.arg for a in args.args],
                         ["self", "kp", "kd", "ki", "cap"])
        self.assertEqual(len(args.defaults), 2)
        self.assertEqual(_num(args.defaults[0]), 0.0)
        self.assertEqual(args.defaults[1].id, "TORQUE_CAP_NM")
        self.assertNotIn("KP", self.control)
        self.assertNotIn("KD", self.control)
        self.assertNotIn("KI_PID", self.control)

    def test_integral_clamp_divergence(self):
        # Divergence, pinned as-is: the +-0.03 integral clamp exists
        # only in pid_compare.run_step (applied after each step);
        # control.TorqueController.step has conditional integration
        # but no clamp constant and no min/max on self.integral.
        self.assertNotIn("INTEGRAL_CLAMP", self.control)
        step = _function(self.control_tree, "step", cls="TorqueController")
        step_src = ast.dump(step)
        self.assertIn("integral", step_src)
        clamp_calls = [n for n in ast.walk(step)
                       if isinstance(n, ast.Call)
                       and isinstance(n.func, ast.Name)
                       and n.func.id in ("min", "max")
                       and "integral" in ast.dump(n)]
        self.assertEqual(clamp_calls, [])
        run_step = _function(self.pid_tree, "run_step")
        clamp_calls = [n for n in ast.walk(run_step)
                       if isinstance(n, ast.Call)
                       and isinstance(n.func, ast.Name)
                       and n.func.id in ("min", "max")
                       and "INTEGRAL_CLAMP" in ast.dump(n)]
        self.assertEqual(len(clamp_calls), 2)  # max(-CLAMP, min(CLAMP, ..))


if __name__ == "__main__":
    unittest.main()
