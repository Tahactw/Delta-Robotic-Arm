"""Static AST contract: ros2/check_constants.py anchors (#488). No exec."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "check_constants.py"
BANNED = {"eval", "exec", "__import__", "system"}


def check(text):
    errors, tree = [], ast.parse(text)
    got = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            try:
                got[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    if got.get("EXPECTED_MM") != {"Rb": 74.65, "Rp": 34.7, "L1": 129.9, "L2": 315.7}:
        errors.append(f"EXPECTED_MM {got.get('EXPECTED_MM')}")
    if got.get("EXPECTED_CAP") != 1.40:
        errors.append("EXPECTED_CAP != 1.40")
    if got.get("JOINTS") != ["motor0", "motor1", "motor2"]:
        errors.append(f"JOINTS {got.get('JOINTS')}")
    if got.get("TOL") != 1e-9:
        errors.append("TOL != 1e-9")
    funcs = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    if funcs != ["from_spec", "from_kinematics", "from_urdf",
                 "from_controllers", "check"]:
        errors.append(f"functions {funcs}")
    imports = []
    for n in tree.body:
        if isinstance(n, ast.Import):
            imports += [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            imports.append(n.module + ":" + ",".join(a.name for a in n.names))
    if imports != ["ast", "re", "sys", "xml.etree.ElementTree", "pathlib:Path"]:
        errors.append(f"imports {imports}")
    doc = ast.get_docstring(tree) or ""
    for anchor in ["AST-parsed", "never imported", "exit 1 on drift"]:
        if anchor not in doc:
            errors.append(f"docstring anchor {anchor!r} missing")
    if '__name__=="__main__"' not in text.replace(" ", ""):
        errors.append("__main__ guard missing")
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func
            name = fn.id if isinstance(fn, ast.Name) else \
                fn.attr if isinstance(fn, ast.Attribute) else None
            if name in BANNED:
                errors.append(f"banned call {name}")
    return errors


class TestCheckConstantsAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("EXPECTED_CAP = 1.40",
                                                "EXPECTED_CAP = 1.41")))
        self.assertTrue(check(self.text.replace('"motor1"', '"motorX"')))


if __name__ == "__main__":
    unittest.main()
