"""Exact static contract for run_manifest.py (#738).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "run_manifest.py"


class TestRunManifestExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 12567)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "01ad77af1432a04f015d3c43f20574a5ea91d245ddbdf988bd28d13512ea5dd2")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 315)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Deterministic run manifest for gazebo-dynamic"))
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, [
            "sha256_file", "file_entry", "discover_inputs",
            "world_versions", "plugin_versions", "script_versions",
            "run_parameters", "env_parameters", "build_manifest",
            "render", "self_test", "main"])
        self.assertIn('if __name__ == "__main__":', self.txt)
        self.assertEqual(lines[-1], "    raise SystemExit(main())")


if __name__ == "__main__":
    unittest.main()
