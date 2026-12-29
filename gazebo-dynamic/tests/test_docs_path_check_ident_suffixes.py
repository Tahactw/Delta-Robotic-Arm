"""docs_path_check.py identifier suffixes vs DOCS_AUDIT.md anchors parity (#4217)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
SUFFIX_COUNT = 110
DISTINCT_SUFFIXES = 36
SUFFIX_SHA256 = "21f83b94bac8613076caedadcb181260b5cec112c41d3ba3f589ace0765fc341"
TAIL_COUNT = 36
TAIL_SHA256 = "eb0f354f426842196c3403eb919ff210f489627eb9de05078916ca9464c2cb60"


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
        self.assertTrue(errors(self.s + "\nsuffixzz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
