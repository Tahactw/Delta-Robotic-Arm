"""Exact static contract for suction_seal.py (#729).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "suction_seal.py"


class TestSuctionSealExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 3095)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "01c374f861ae16423af89943a5d0b9a030d70031829fd32dd1b6531fb88a402b")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 79)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Analytic before/after for sealed suction, Issue #83"))
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, ["simulate_lateral", "main"])
        assigns = {}
        for node in self.tree.body:
            if isinstance(node, ast.Assign) and isinstance(
                    node.targets[0], ast.Name):
                assigns[node.targets[0].id] = ast.literal_eval(node.value)
        self.assertEqual(assigns, {"K_N_PER_M": 180.0, "C_N_S_PER_M": 10.0,
                                   "CAP_N": 8.0, "MASS_KG": 0.05})
        for token in ("import math", '"law"', '"mean_mm"', '"p95_mm"',
                      '"max_mm"', '"peak_force_n"', '"final_mm"',
                      'if __name__ == "__main__":'):
            self.assertIn(token, self.txt)
        self.assertEqual(lines[-1], "    main()")


if __name__ == "__main__":
    unittest.main()
