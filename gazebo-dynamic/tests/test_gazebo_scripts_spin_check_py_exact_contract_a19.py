"""Exact static contract for spin_check.py (#752).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "spin_check.py"


class TestSpinCheckExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 13985)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "e8b79ad7f8c236449dcf28e6d6e8c243552aaae75f11a42dfec3e059ff7f80d3")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 342)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Measure forearm axial spin from seeded Delta control logs"))
        imports = []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                imports += [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                imports += [f"{node.module}.{a.name}" for a in node.names]
        self.assertEqual(imports, [
            "__future__.annotations", "argparse", "csv", "json",
            "math", "sys", "pathlib.Path"])
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, [
            "_finite_float", "load_log", "episodes", "fit_tau",
            "forced_mask", "analyse", "proposed_flags", "main"])
        for token in ("EXPECTED_HEADER", "SPIN_COLS", "REQUIRED_COLS",
                      "PROPOSED", 'if __name__ == "__main__":'):
            self.assertIn(token, self.txt)
        self.assertEqual(lines[-1], "    raise SystemExit(main())")


if __name__ == "__main__":
    unittest.main()
