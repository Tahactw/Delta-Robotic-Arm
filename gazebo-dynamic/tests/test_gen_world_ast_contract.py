"""Static AST contract: gen_world.py anchors (#486). Never imports it."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "gen_world.py"
BANNED = {"eval", "exec", "__import__", "subprocess", "system"}
FUNCS = ["v", "quat_z_to", "R_axis", "rpy_from_R", "R_z_to", "mat", "link",
         "box", "cyl", "sph", "robot", "cube", "boxbin", "world"]


def defaults(fn):
    args = fn.args.args[-len(fn.args.defaults):] if fn.args.defaults else []
    return {a.arg: ast.literal_eval(d) for a, d in zip(args, fn.args.defaults)}


def check(text):
    errors, tree = [], ast.parse(text)
    if "[0.,0.,0.3539]" not in text.replace(" ", ""):
        errors.append("HOME [0., 0., 0.3539] missing")
    module_ik = [n for n in tree.body if isinstance(n, ast.Assign)
                 and isinstance(n.value, ast.Call)
                 and isinstance(n.value.func, ast.Name) and n.value.func.id == "ik"]
    if len(module_ik) != 1:
        errors.append("module-level ik call count != 1")
    imports = []
    for n in tree.body:
        if isinstance(n, ast.Import):
            imports += [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            imports.append(n.module + ":" + ",".join(a.name for a in n.names))
    want = ["numpy", "sys", "os", "kinematics:ik,Rb,Rp,L1,L2,ZB,PHIS", "scenario"]
    if imports != want:
        errors.append(f"imports {imports} != {want}")
    funcs = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    for name in FUNCS:
        if name not in funcs:
            errors.append(f"function {name} missing")
    if "cube" in funcs and defaults(funcs["cube"]) != {
            "z": 0.20, "mass": 0.05, "size": 0.04, "inertia": 1.3e-5}:
        errors.append(f"cube defaults {defaults(funcs['cube'])}")
    if "boxbin" in funcs and defaults(funcs["boxbin"]) != {"width": 0.105}:
        errors.append("boxbin width default != 0.105")
    if "world" in funcs and defaults(funcs["world"]) != {
            "seed": 7, "n": 6, "belt": 0.10, "sc": None}:
        errors.append(f"world defaults {defaults(funcs['world'])}")
    for pair in ["0.85,0.35", "0.55,0.42", "0.10,0.72", "0.0,0.38", "0.25,0.60"]:
        if f"metal,rough={pair}" not in text.replace(" ", ""):
            errors.append(f"PBR pair {pair} missing")
    if "<mu>0.8</mu><mu2>0.8</mu2>" not in text:
        errors.append("friction mu/mu2 0.8 missing")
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


class TestGenWorldAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("0.3539", "0.36")))
        self.assertTrue(check(self.text.replace("belt=0.10", "belt=0.11")))


if __name__ == "__main__":
    unittest.main()
