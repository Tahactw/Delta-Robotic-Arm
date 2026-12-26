"""Static AST contract for legacy pickplace/scripts/robot.py (#485).

Exact whole-source pin is acceptance: any append/removal/rewording
fails. Structured AST pins document the legacy bound; this does not
upgrade the source to canonical/verified or endorse its constants.
Never imports or executes the source. No simulation.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "scripts" / "robot.py"


class TestPickplaceRobotStaticContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.tree = ast.parse(cls.data.decode("utf-8"))

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 3030)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "5b952a4fac5817fb30793c8ec967d7e19208cce3e403100ad8576035ef9719f2")

    def test_docstring_and_imports(self):
        self.assertEqual(
            ast.get_docstring(self.tree),
            "Delta kinematics (STEP-measured, firmware-verified) "
            "+ link pose solver.")
        imports = []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                imports += [(a.name, a.asname) for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                imports += [(f"{node.module}.{a.name}", a.asname)
                            for a in node.names]
        self.assertEqual(imports, [("math", None), ("numpy", "np"),
                                   ("scipy.spatial.transform.Rotation",
                                    "Rot")])

    def test_constants(self):
        assigns = {}
        for node in self.tree.body:
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Tuple):
                        for elt, val in zip(target.elts, node.value.elts):
                            assigns[elt.id] = ast.literal_eval(val)
                    elif isinstance(target, ast.Name):
                        assigns[target.id] = ast.unparse(node.value)
        self.assertEqual(assigns["R_BASE"], 0.075)
        self.assertEqual(assigns["R_EFF"], 0.0348)
        self.assertEqual(assigns["L_UPPER"], 0.1299)
        self.assertEqual(assigns["L_FORE"], 0.3164)
        self.assertEqual(assigns["Z_BASE"], 0.358)
        self.assertEqual(assigns["ROD_OFFSET"], 0.0286)
        self.assertIn("-60, 60, 180", assigns["PHIS"])
        self.assertEqual(assigns["ROT"], "math.radians(30)")
        self.assertEqual(assigns["HOME"], "np.array([0.0, 0.0, 0.105])")

    def test_function_set_and_signatures_in_order(self):
        defs = []
        for node in self.tree.body:
            if isinstance(node, ast.FunctionDef):
                defs.append((node.name,
                             [a.arg for a in node.args.args]))
            elif isinstance(node, ast.ClassDef):
                defs.append((node.name, [
                    (n.name, [a.arg for a in n.args.args])
                    for n in node.body if isinstance(n, ast.FunctionDef)]))
        self.assertEqual(defs, [
            ("inverse_kinematics", ["p"]),
            ("link_poses", ["p"]),
            ("smoothstep", ["a"]),
            ("Trajectory", [("__init__", ["self", "waypoints"]),
                            ("at", ["self", "t"]),
                            ("end", ["self"])]),
        ])


if __name__ == "__main__":
    unittest.main()
