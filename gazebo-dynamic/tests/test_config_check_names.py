"""config_check.py name references vs CONTROL.md anchors parity (#2655)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COUNT = 401
SHA256 = "4af64cfd709d747c79cb730ae0afa55888461838998737e9514d9da9b3904233"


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
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq\n", self.d))


if __name__ == "__main__":
    unittest.main()
