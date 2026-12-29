"""gen_world.py identifier suffixes vs README.md anchors parity (#4218)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
SUFFIX_COUNT = 900
DISTINCT_SUFFIXES = 156
SUFFIX_SHA256 = "171cb114f24b6ebd312a8a0d1a15582b4aff4d7ce613ed5cb9f66d746c73227d"
TAIL_COUNT = 156
TAIL_SHA256 = "caa8fd5d833ccb155b3cad1f572dfb80e84f8177a7cd578a3f1568c9b22a43f8"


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
    suffixes = [v[-3:] for v in vals]
    tails = sorted(set(suffixes))
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(suffixes) != SUFFIX_COUNT or len(tails) != DISTINCT_SUFFIXES:
        errs.append("identifier suffix counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(suffixes)).encode()).hexdigest()
    if digest != SUFFIX_SHA256:
        errs.append("identifier suffix distribution drifted; update pin")
    if len(tails) != TAIL_COUNT:
        errs.append("identifier suffix tail count drifted; update pin")
    tdigest = hashlib.sha256(json.dumps(tails).encode()).hexdigest()
    if tdigest != TAIL_SHA256:
        errs.append("identifier suffix tails drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nsuffixzz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
