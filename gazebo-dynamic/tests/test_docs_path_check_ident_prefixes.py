"""docs_path_check.py identifier prefixes vs DOCS_AUDIT.md anchors parity (#4187)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
PREFIX_COUNT = 110
DISTINCT_PREFIXES = 38
PREFIX_SHA256 = "a290eb1692d561ef53e3edad4321d7622ff8d55ad4778d174e48d01b264ba067"
ROOT_COUNT = 38
ROOT_SHA256 = "bf9c216d90a360bfcc6feef0c9f4d5317e249c8b22e49ef9b0d25acde17120ba"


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
        self.assertTrue(errors(self.s + "\nzzprefix = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
