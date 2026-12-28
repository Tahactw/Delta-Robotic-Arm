"""hw_interface_check.py name references vs HARDWARE_INTERFACE.md anchors parity (#2654)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COUNT = 141
SHA256 = "9a0cef404a311adbc6eeda7997b320e033d4a3a6a356e67f7b452c83bb02930e"


def names(script):
    return [n.id
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Name)]


def errors(script, doc):
    errs = []
    got = names(script)
    digest = hashlib.sha256(json.dumps(got).encode()).hexdigest()
    if len(got) != COUNT or digest != SHA256:
        errs.append(f"names drifted: {len(got)} {digest}")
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
        self.assertTrue(errors(self.s + "\nq\n", self.d))


if __name__ == "__main__":
    unittest.main()
