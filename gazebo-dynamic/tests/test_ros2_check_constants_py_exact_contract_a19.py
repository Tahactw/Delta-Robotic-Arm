"""Exact static contract for ros2/check_constants.py (#667).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "check_constants.py"


class TestCheckConstantsExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 4499)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "aa899aaf219e094ead532f2fc0ec8e215aab002a698cd434f429c89e4b0e8c57")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 121)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        imports = []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                imports += [(a.name, a.asname) for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                imports += [(f"{node.module}.{a.name}", a.asname)
                            for a in node.names]
        self.assertEqual(imports, [
            ("ast", None), ("re", None), ("sys", None),
            ("xml.etree.ElementTree", "ET"), ("pathlib.Path", None)])
        assigns = {}
        for node in self.tree.body:
            if isinstance(node, ast.Assign) and isinstance(
                    node.targets[0], ast.Name):
                assigns[node.targets[0].id] = ast.literal_eval(node.value)
        self.assertEqual(assigns["EXPECTED_MM"],
                         {"Rb": 74.65, "Rp": 34.7, "L1": 129.9, "L2": 315.7})
        self.assertEqual(assigns["EXPECTED_CAP"], 1.40)
        self.assertEqual(assigns["JOINTS"], ["motor0", "motor1", "motor2"])
        self.assertEqual(assigns["TOL"], 1e-9)
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, ["from_spec", "from_kinematics",
                                 "from_urdf", "from_controllers", "check"])
        self.assertIn('if __name__ == "__main__":', self.txt)


if __name__ == "__main__":
    unittest.main()
