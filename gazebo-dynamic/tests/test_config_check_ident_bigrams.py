"""config_check.py identifier bigrams vs CONTROL.md anchors parity (#4128)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
BIGRAM_COUNT = 555
DISTINCT_BIGRAMS = 412
BIGRAM_SHA256 = "51297da35633231b36fccb510a25ad168b1e16ff5eb055dee66524700d678740"
ROOT_COUNT = 134
ROOT_SHA256 = "64a1a3d4f0f564d31f015850b83651ba65a4fb436355118dea2c61678079d513"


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
    bigrams = [f"{vals[i]} {vals[i + 1]}" for i in range(len(vals) - 1)]
    roots = sorted({b.split()[0] for b in bigrams})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(bigrams) != BIGRAM_COUNT or len(set(bigrams)) != DISTINCT_BIGRAMS:
        errs.append("identifier bigram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(bigrams)).encode()).hexdigest()
    if digest != BIGRAM_SHA256:
        errs.append("identifier bigram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier bigram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier bigram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_bigram = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
