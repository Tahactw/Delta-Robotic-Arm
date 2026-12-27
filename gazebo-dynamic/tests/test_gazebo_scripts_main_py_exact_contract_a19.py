"""Exact static contract for gazebo scripts/main.py (#767).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "main.py"


class TestGazeboMainExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 15524)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "6c87579505ac6d27464dd15f95fa5caa87fc3f7fbb1803177933d50953ed07ed")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 318)
        self.assertEqual(lines[0], "#!/usr/bin/env python3")
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Vision-guided dynamic pick & place."))
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, [
            "detect", "update_vision", "img_cb", "pose_cb", "set_phase",
            "step", "send_q", "suction", "belt", "read_telemetry",
            "record", "move", "dwell", "write_result"])
        self.assertTrue(lines[-1].startswith(
            "sys.stdout.flush(); os._exit(1 if run_error else 0)"))


if __name__ == "__main__":
    unittest.main()
