"""hw_interface_check.py imported modules vs HARDWARE_INTERFACE.md anchors parity (#1404)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IMPORTS = ['json', 'math', 'sys', 'pathlib']


def imports(script):
    mods = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Import):
            mods += [a.name.split(".")[0] for a in n.names]
        if isinstance(n, ast.ImportFrom) and n.module:
            mods.append(n.module.split(".")[0])
    return mods


def errors(script, doc):
    errs = []
    if imports(script) != IMPORTS:
        errs.append(f"imports drifted: {imports(script)}")
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors("import os\n" + self.s, self.d))


if __name__ == "__main__":
    unittest.main()
