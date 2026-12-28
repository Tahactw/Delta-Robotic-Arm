"""validate_world.py function parameters vs RUNBOOK.md (#1353).

Static only: AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def signatures():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sigs = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.FunctionDef):
            sigs[n.name] = [a.arg for a in n.args.args]
    return sigs


class ValidateWorldParams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sigs = signatures()
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_signatures_exact(self):
        self.assertEqual(self.sigs["discover_inputs"], ["inputs"])
        self.assertEqual(self.sigs["element_path"],
                         ["element", "parents"])
        self.assertEqual(self.sigs["resolve_model_uri"],
                         ["self", "value"])
        self.assertEqual(self.sigs["resolve_plugin"],
                         ["self", "value"])
        self.assertEqual(self.sigs["render_text"], ["reports"])
        self.assertEqual(self.sigs["build_parser"], [])

    def test_runbook_parameter_anchors(self):
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.flat)
        self.assertIn("SEED=7, CUBES=6, BELT=0.10", self.flat)

    def test_param_names_absent_from_runbook(self):
        for name in ("discover_inputs", "resolve_model_uri",
                     "validate_world"):
            self.assertNotIn(name, self.flat)


if __name__ == "__main__":
    unittest.main()
