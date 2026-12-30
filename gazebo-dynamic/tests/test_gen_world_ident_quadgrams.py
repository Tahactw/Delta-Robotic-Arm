"""gen_world.py identifier quadgrams vs README.md anchors parity (#4248)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
QUADGRAM_COUNT = 897
DISTINCT_QUADGRAMS = 818
QUADGRAM_SHA256 = "1e333d19b4d1c0f96b2699b3788473e1cd1d66a394a89548b77713b689335302"
ROOT_COUNT = 168
ROOT_SHA256 = "dbb2ca88b8c6e4cf055d3d4e35e0b8bd405a4e9a91eb72e1ad375bf6ce4838fa"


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
    quads = [" ".join(vals[i:i + 4]) for i in range(len(vals) - 3)]
    roots = sorted({q.split()[0] for q in quads})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(quads) != QUADGRAM_COUNT or len(set(quads)) != DISTINCT_QUADGRAMS:
        errs.append("identifier quadgram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(quads)).encode()).hexdigest()
    if digest != QUADGRAM_SHA256:
        errs.append("identifier quadgram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier quadgram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier quadgram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_quad = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
