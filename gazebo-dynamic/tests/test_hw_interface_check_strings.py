"""hw_interface_check.py string literals vs HARDWARE_INTERFACE.md anchors parity (#3014)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
STRING_COUNT = 64
STRING_SHA256 = "91a0217d92d719499c30b135f5b2cabedf53a0f4ec71bb62e697f36405a98f61"


def strings(script):
    return [n.value for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Constant) and isinstance(n.value, str)]


def errors(script, doc):
    errs = []
    vals = strings(script)
    if len(vals) != STRING_COUNT:
        errs.append(f"string count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != STRING_SHA256:
        errs.append("string list drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
