"""Exact static contract for docs_path_check.py (#687).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "docs_path_check.py"


class TestDocsPathCheckExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 1744)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "54fdfc82c40ee688b60e135620dda70a6a10f248bd920ecebb33ec3bc78fef00")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 39)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Docs path checker (#243)"))
        imports = []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                imports += [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                imports += [f"{node.module}.{a.name}" for a in node.names]
        self.assertEqual(imports, ["re", "sys", "pathlib.Path"])
        assigns = [n.targets[0].id for n in self.tree.body
                   if isinstance(n, ast.Assign)
                   and isinstance(n.targets[0], ast.Name)]
        self.assertEqual(assigns, ["TOKEN", "EXT", "GENERATED"])
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, ["extract_paths", "missing_paths", "main"])
        for token in ('"DOCS_AUDIT.md"', '"FILE_MAP.md"', '"DRIFT"',
                      '"OK"', "return 1 if bad else 0"):
            self.assertIn(token, self.txt)
        self.assertLess(self.txt.index("DOCS_AUDIT.md"),
                        self.txt.index("FILE_MAP.md"))
        self.assertEqual(lines[-1],
                         'if __name__=="__main__": sys.exit(main())')


if __name__ == "__main__":
    unittest.main()
