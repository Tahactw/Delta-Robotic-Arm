"""Exact static contract for gazebo scripts/make_assets.py (#713).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "make_assets.py"


class TestMakeAssetsExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 2831)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "b898668c3d13d3f4e3402921c710ed4f09538500b76f0494c4b2cf16718f52e0")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 57)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Presentation assets from a finished run (issue #8)."))
        imports = []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                imports += [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                imports += [f"{node.module}.{a.name}" for a in node.names]
        self.assertEqual(imports, ["json", "os", "subprocess", "sys"])
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, ["probe", "grab", "main"])
        for token in ("ROOT", "VIDEO", "OUT", "1280", "720",
                      "fps=1,scale=320:180,tile=6x6",
                      "fps=12,scale=640:-1",
                      'if __name__ == "__main__":'):
            self.assertIn(token, self.txt)
        self.assertEqual(lines[-1], "    main()")


if __name__ == "__main__":
    unittest.main()
