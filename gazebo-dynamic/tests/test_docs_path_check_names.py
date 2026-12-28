"""docs_path_check.py name references vs DOCS_AUDIT.md anchors parity (#2653)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COUNT = 78
SHA256 = "9504ce8dd866ebb88194dedf10cddc90ffbdcc64d938d8e0a49e0290f8a58b05"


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
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq\n", self.d))


if __name__ == "__main__":
    unittest.main()
