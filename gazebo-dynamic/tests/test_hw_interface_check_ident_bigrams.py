"""hw_interface_check.py identifier bigrams vs HARDWARE_INTERFACE.md anchors parity (#4127)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
BIGRAM_COUNT = 203
DISTINCT_BIGRAMS = 173
BIGRAM_SHA256 = "57d270d15dec01546a0e0d26675ae906861c766d447629dc7e182d6aed8b10cb"
ROOT_COUNT = 59
ROOT_SHA256 = "43ab75ce06717c7c6a0d55c3225076a1362de80d950417e490931df5b1736994"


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
        self.assertTrue(errors(self.s + "\nzz_bigram = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
