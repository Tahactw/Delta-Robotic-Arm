"""Static AST contract: control.py cap/classes (#489). Never imports it."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "control.py"
CLASSES = ["SCurveProfile", "PathSegment", "TorqueController",
           "BacklashCompensator", "DropPlanner", "ActuatorModel", "PhaseLogger"]
BANNED = {"eval", "exec", "__import__", "subprocess", "system"}


def check(text):
    errors, tree = [], ast.parse(text)
    caps = [n for n in tree.body if isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "TORQUE_CAP_NM"
                    for t in n.targets)]
    if len(caps) != 1 or ast.literal_eval(caps[0].value) != 1.40:
        errors.append("TORQUE_CAP_NM not exactly one 1.40 assignment")
    imports = []
    for n in tree.body:
        if isinstance(n, ast.Import):
            imports += [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            imports.append(n.module + ":" + ",".join(a.name for a in n.names))
    if imports != ["math", "dataclasses:dataclass,field"]:
        errors.append(f"imports {imports}")
    classes = [n.name for n in tree.body if isinstance(n, ast.ClassDef)]
    for name in CLASSES:
        if name not in classes:
            errors.append(f"class {name} missing")
    funcs = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    if "gravity_inertia_feedforward" not in funcs:
        errors.append("gravity_inertia_feedforward missing")
    guard = funcs.get("_require_finite")
    if guard is None or "math.isfinite" not in text or not any(
            isinstance(n, ast.Raise) for n in ast.walk(guard)):
        errors.append("_require_finite ValueError/isfinite guard missing")
    doc = ast.get_docstring(tree) or ""
    for anchor in ["cap kept", "not* removed or shrunk", "Off by default",
                   "final cube poses"]:
        if anchor not in doc:
            errors.append(f"docstring anchor {anchor!r} missing")
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func
            name = fn.id if isinstance(fn, ast.Name) else \
                fn.attr if isinstance(fn, ast.Attribute) else None
            if name in BANNED:
                errors.append(f"banned call {name}")
    return errors


class TestControlAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("TORQUE_CAP_NM = 1.40",
                                                "TORQUE_CAP_NM = 1.41")))
        self.assertTrue(check(self.text.replace("math.isfinite(value)", "True")))


if __name__ == "__main__":
    unittest.main()
