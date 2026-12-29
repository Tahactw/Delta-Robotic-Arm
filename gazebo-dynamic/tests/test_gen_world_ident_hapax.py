"""gen_world.py identifier hapax vs README.md anchors parity (#4428)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
HAPAX_COUNT = 30
HAPAX_SHA256 = "30647dfb624698f2c3f4b4d7d7ca17c6fe9cfeefb8d892d4a10e7685b482defd"


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    counts = Counter(vals)
    hapax = sorted(k for k, v in counts.items() if v == 1)
    if len(vals) != IDENT_COUNT or len(counts) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if len(hapax) != HAPAX_COUNT:
        errs.append("identifier hapax count drifted; update pin")
    digest = hashlib.sha256(json.dumps(hapax).encode()).hexdigest()
    if digest != HAPAX_SHA256:
        errs.append("identifier hapax set drifted; update pin deliberately")
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzhapax = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
