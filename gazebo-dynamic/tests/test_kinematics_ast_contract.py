"""Static AST contract: kinematics.py anchors (#473). Never imports it."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"
CONSTANTS = {"Rb": 0.07465, "Rp": 0.0347, "L1": 0.1299, "L2": 0.3157, "ZB": 0.62}
BANNED = {"eval", "exec", "__import__", "subprocess", "system"}


def check(text):
    errors = []
    tree = ast.parse(text)
    assigns = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            if len(node.targets) == 1 and isinstance(node.targets[0], ast.Tuple):
                for name, val in zip(node.targets[0].elts, node.value.elts):
                    if isinstance(name, ast.Name) and isinstance(val, ast.Constant):
                        assigns[name.id] = val.value
            elif len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) \
                    and isinstance(node.value, ast.Constant):
                assigns[node.targets[0].id] = node.value.value
    for name, want in CONSTANTS.items():
        if assigns.get(name) != want:
            errors.append(f"{name} = {assigns.get(name)} != {want}")
    if "[90., 210., 330.]" not in text:
        errors.append("PHIS degrees [90., 210., 330.] missing")
    funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
    if [f.name for f in funcs] != ["ik"]:
        errors.append(f"public functions {[f.name for f in funcs]} != [ik]")
    else:
        ik = funcs[0]
        if [a.arg for a in ik.args.args] != ["p"]:
            errors.append("ik signature != ik(p)")
        raises = [n for n in ast.walk(ik) if isinstance(n, ast.Raise)]
        ve = [r for r in raises if isinstance(r.exc, ast.Call)
              and isinstance(r.exc.func, ast.Name) and r.exc.func.id == "ValueError"]
        if len(ve) < 2:
            errors.append("finite/unreachable ValueError raises missing")
        if "isfinite" not in text or "expected three finite coordinates" not in text:
            errors.append("finite-input guard missing")
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func
            name = fn.id if isinstance(fn, ast.Name) else \
                fn.attr if isinstance(fn, ast.Attribute) else None
            if name in BANNED:
                errors.append(f"banned call {name}")
    if '__name__=="__main__"' not in text.replace(" ", ""):
        errors.append("__main__ guard missing")
    return errors


class TestKinematicsAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("0.3157", "0.3158")))
        mutated = self.text.replace(
            "if p.shape != (3,) or not np.all(np.isfinite(p)):",
            "if False:").replace("expected three finite coordinates", "bad point")
        self.assertTrue(check(mutated))


if __name__ == "__main__":
    unittest.main()
