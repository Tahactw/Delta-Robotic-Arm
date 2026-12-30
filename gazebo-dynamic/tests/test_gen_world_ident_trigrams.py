"""gen_world.py identifier trigrams vs README.md anchors parity (#4158)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
TRIGRAM_COUNT = 898
DISTINCT_TRIGRAMS = 745
TRIGRAM_SHA256 = "e315af2ba80e9c4778c0e9dad954e969b4ad3fe67eb57bf8cb9fbfd305b40fb2"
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
    trigrams = [f"{vals[i]} {vals[i + 1]} {vals[i + 2]}"
                for i in range(len(vals) - 2)]
    roots = sorted({t.split()[0] for t in trigrams})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(trigrams) != TRIGRAM_COUNT or len(set(trigrams)) != DISTINCT_TRIGRAMS:
        errs.append("identifier trigram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(trigrams)).encode()).hexdigest()
    if digest != TRIGRAM_SHA256:
        errs.append("identifier trigram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier trigram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier trigram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_trigram = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
