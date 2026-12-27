"""Cross-file geometry parity pin (#903, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/kinematics.py and
scripts/delta_kinematics.py; never import or execute either.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _const(node):
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_const(node.operand)
    raise AssertionError(f"not a numeric constant: {ast.dump(node)}")


def _assigns(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        if isinstance(target, ast.Tuple) and isinstance(node.value, ast.Tuple):
            for name, val in zip(target.elts, node.value.elts):
                out[name.id] = _const(val)
        elif isinstance(target, ast.Name):
            try:
                out[target.id] = _const(node.value)
            except AssertionError:
                out[target.id] = node.value  # keep AST for PHIS etc.
    return out


def _phi_degrees(node):
    # kinematics: np.deg2rad([90., 210., 330.])
    # delta_kinematics: [math.radians(a) for a in (-60, 60, 180)]
    if isinstance(node, ast.Call) and node.args and isinstance(node.args[0], ast.List):
        return [_const(e) for e in node.args[0].elts]
    if isinstance(node, ast.ListComp):
        return [_const(e) for e in node.generators[0].iter.elts]
    raise AssertionError(f"unexpected PHIS form: {ast.dump(node)}")


class KinematicsGeometryParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gz = _assigns(ROOT / "gazebo-dynamic/scripts/kinematics.py")
        cls.root = _assigns(ROOT / "scripts/delta_kinematics.py")

    def test_pinned_values(self):
        self.assertEqual(
            {k: self.gz[k] for k in ("Rb", "Rp", "L1", "L2", "ZB")},
            {"Rb": 0.07465, "Rp": 0.0347, "L1": 0.1299, "L2": 0.3157, "ZB": 0.62},
        )
        self.assertEqual(
            {k: self.root[k] for k in
             ("R_BASE", "R_EFF", "L_UPPER", "L_FORE", "Z_BASE", "ROD_OFFSET",
              "EFF_HOME_Z")},
            {"R_BASE": 0.075, "R_EFF": 0.0348, "L_UPPER": 0.1299,
             "L_FORE": 0.3164, "Z_BASE": 0.358, "ROD_OFFSET": 0.0286,
             "EFF_HOME_Z": 0.0703},
        )

    def test_agreement_and_exact_divergence(self):
        pairs = [("Rb", "R_BASE"), ("Rp", "R_EFF"),
                 ("L1", "L_UPPER"), ("L2", "L_FORE"), ("ZB", "Z_BASE")]
        diffs = {g: round(self.gz[g] - self.root[r], 10) for g, r in pairs}
        self.assertEqual(diffs, {"Rb": -0.00035, "Rp": -0.0001, "L1": 0.0,
                                 "L2": -0.0007, "ZB": 0.262})
        # Only the upper-arm length agrees exactly today.
        self.assertEqual([g for g, d in diffs.items() if d == 0.0], ["L1"])

    def test_phis_diverge(self):
        self.assertEqual(_phi_degrees(self.gz["PHIS"]), [90.0, 210.0, 330.0])
        self.assertEqual(_phi_degrees(self.root["PHIS"]), [-60.0, 60.0, 180.0])


if __name__ == "__main__":
    unittest.main()
