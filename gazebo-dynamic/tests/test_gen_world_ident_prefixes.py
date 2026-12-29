"""gen_world.py identifier prefixes vs README.md anchors parity (#4188)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
PREFIX_COUNT = 900
DISTINCT_PREFIXES = 145
PREFIX_SHA256 = "c3d65d778e087328218ac269c1603e4d51b5a3d8da3cdb76097532b2e8d37a27"
ROOT_COUNT = 145
ROOT_SHA256 = "b5e4d51f2e29602015828e51df89af9eac7211b4fdbc8e0d7119512e67b34ee6"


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
    prefixes = [v[:3] for v in vals]
    roots = sorted(set(prefixes))
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(prefixes) != PREFIX_COUNT or len(roots) != DISTINCT_PREFIXES:
        errs.append("identifier prefix counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(prefixes)).encode()).hexdigest()
    if digest != PREFIX_SHA256:
        errs.append("identifier prefix distribution drifted; update pin")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier prefix root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier prefix roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzzprefix = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
