"""Exact static contract for scripts/generate_model.py (#707).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "scripts" / "generate_model.py"


class TestGenerateModelExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 11546)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "5a166e576112d7d56e4c62855bcf879cc1de97ef232caa4f846b16c7579b1310")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 254)
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Generate models/DeltaFixed/model.sdf"))
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, [
            "add", "sub", "scale", "cross", "norm", "transpose", "cols",
            "rpy_from_matrix", "mat_mul", "rot_z", "pose_str", "link",
            "mesh_visual", "build_model", "build_world"])
        for token in ("THETA0", "ROT", 'if __name__ == "__main__":'):
            self.assertIn(token, self.txt)
        self.assertEqual(
            lines[-1],
            '    print("home theta deg:", round(math.degrees(THETA0), 2))')


if __name__ == "__main__":
    unittest.main()
