"""Static AST contract: gen_world.py anchors (#486). Never imports it.

gen_world calls ik(HOME) at module level and needs numpy, so this test
parses the source with ast only. Static anchors only: no
world-generation or physics claim.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "gen_world.py"
FUNCTIONS = ["v", "quat_z_to", "R_axis", "rpy_from_R", "R_z_to", "mat",
             "link", "box", "cyl", "sph", "robot", "cube", "boxbin", "world"]
DEFAULTS = {
    "cube": {"z": 0.20, "mass": 0.05, "size": 0.04, "inertia": 1.3e-5},
    "boxbin": {"width": 0.105},
    "world": {"seed": 7, "n": 6, "belt": 0.10, "sc": None},
}
PBR_PAIRS = [(0.85, 0.35), (0.55, 0.42), (0.10, 0.72), (0.0, 0.38),
             (0.25, 0.60)]
BANNED = {"eval", "exec", "__import__", "subprocess", "system"}


def _literal(node):
    try:
        return ast.literal_eval(node)
    except (ValueError, SyntaxError):
        return object()


def check(text):
    errors = []
    tree = ast.parse(text)

    # Imports: exactly numpy/sys/os, kinematics names, scenario as sc_mod.
    plain, froms = [], []
    for node in tree.body:
        if isinstance(node, ast.Import):
            plain += [(a.name, a.asname) for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            froms.append((node.module,
                          [(a.name, a.asname) for a in node.names]))
    if plain != [("numpy", "np"), ("sys", None), ("os", None),
                 ("scenario", "sc_mod")]:
        errors.append(f"imports {plain} != numpy/sys/os/scenario-as-sc_mod")
    want_from = [("kinematics", [(n, None) for n in
                                  ("ik", "Rb", "Rp", "L1", "L2", "ZB",
                                   "PHIS")])]
    if froms != want_from:
        errors.append(f"from-imports {froms} != {want_from}")

    # HOME from [0., 0., 0.3539]; Q0, ELB = ik(HOME) the only
    # module-level ik call.
    home = None
    module_ik = []
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) \
                and node.targets[0].id == "HOME":
            home = node.value
        for sub in ast.walk(node) if not isinstance(
                node, ast.FunctionDef) else []:
            if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name) \
                    and sub.func.id == "ik":
                module_ik.append((node, sub))
    if home is None or not isinstance(home, ast.Call) \
            or ast.unparse(home.func) != "np.array" \
            or len(home.args) != 1 \
            or _literal(home.args[0]) != [0.0, 0.0, 0.3539]:
        errors.append("HOME != np.array([0., 0., 0.3539])")
    if len(module_ik) != 1:
        errors.append(f"module-level ik calls {len(module_ik)} != 1")
    else:
        stmt, call = module_ik[0]
        targets = stmt.targets[0] if isinstance(stmt, ast.Assign) else None
        names = [e.id for e in targets.elts] if isinstance(
            targets, ast.Tuple) else []
        if names != ["Q0", "ELB"] or [ast.unparse(a) for a in call.args] \
                != ["HOME"]:
            errors.append("module ik call is not Q0, ELB = ik(HOME)")

    # Public functions and pinned defaults.
    funcs = {n.name: n for n in tree.body
             if isinstance(n, ast.FunctionDef)}
    if list(funcs) != FUNCTIONS:
        errors.append(f"functions {list(funcs)} != {FUNCTIONS}")
    for fname, want in DEFAULTS.items():
        fn = funcs.get(fname)
        if fn is None:
            continue
        args = fn.args.args
        defaults = fn.args.defaults
        got = {a.arg: _literal(d) for a, d in
               zip(args[len(args) - len(defaults):], defaults)}
        for key, value in want.items():
            if got.get(key, object()) != value:
                errors.append(f"{fname} default {key}={got.get(key)} "
                              f"!= {value}")

    # mat PBR metal/rough pairs, in source order.
    pairs = []
    mat = funcs.get("mat")
    if mat is not None:
        for node in ast.walk(mat):
            if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                    and isinstance(node.targets[0], ast.Tuple) \
                    and [e.id for e in node.targets[0].elts
                         if isinstance(e, ast.Name)] == ["metal", "rough"] \
                    and isinstance(node.value, ast.Tuple):
                pairs.append(tuple(_literal(e) for e in node.value.elts))
    if pairs != PBR_PAIRS:
        errors.append(f"mat PBR pairs {pairs} != {PBR_PAIRS}")

    # Friction mu/mu2 = 0.8 in link.
    link = funcs.get("link")
    link_text = ast.unparse(link) if link is not None else ""
    if "<mu>0.8</mu>" not in link_text or "<mu2>0.8</mu2>" not in link_text:
        errors.append("link friction mu/mu2 = 0.8 missing")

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


class TestGenWorldAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("0.3539", "0.36")))
        self.assertTrue(check(self.text.replace(
            "def world(seed=7, n=6, belt=0.10, sc=None):",
            "def world(seed=7, n=6, belt=0.11, sc=None):")))


if __name__ == "__main__":
    unittest.main()
