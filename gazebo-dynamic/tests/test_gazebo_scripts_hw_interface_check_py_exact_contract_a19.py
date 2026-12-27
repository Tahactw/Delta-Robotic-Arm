"""Exact static contract for hw_interface_check.py (#722).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"


class TestHwInterfaceCheckExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 3764)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "dee0af6a287b1bb3630db8145bdcbdcb047cf4d604c17e45efbc1927412a3834")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 82)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Validate the Delta hardware-interface contract (Issue #77)."))
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, ["check", "self_test", "main"])
        for token in ("1.40", "REQUIRED_SIGNALS", "--self-test",
                      "hardware_interface.json",
                      'if __name__ == "__main__":'):
            self.assertIn(token, self.txt)
        self.assertEqual(lines[-1], "    sys.exit(main())")


if __name__ == "__main__":
    unittest.main()
