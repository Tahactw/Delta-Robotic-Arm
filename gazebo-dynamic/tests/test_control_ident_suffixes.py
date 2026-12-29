"""control.py identifier suffixes vs CONTROL.md anchors parity (#4216)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
SUFFIX_COUNT = 963
DISTINCT_SUFFIXES = 141
SUFFIX_SHA256 = "0c521db09e64035b155c2fb695b016a5a6333122a8a16fbf5a69bf9fa86d9a52"
TAIL_COUNT = 141
TAIL_SHA256 = "4e8c429aa48d1174eb8b5ceefae360cda9333e15bb19e54e9ac44a8d329062f4"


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
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nsuffixzz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
