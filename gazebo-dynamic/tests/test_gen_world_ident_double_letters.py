"""gen_world.py identifier double letters vs README.md anchors parity (#4308)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DOUBLE_COUNT = 46
DOUBLE_HISTOGRAM = {'dd': 3, 'ee': 9, 'ff': 3, 'll': 4, 'pp': 5, 'rr': 13, 'ss': 9}
DOUBLE_SHA256 = "c1d0c928c838180f9c594661b4b3ee4ae1ff4357edaebd77ae3a68177bf8bf25"


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def double_letters(vals):
    out = []
    for v in vals:
        for i in range(len(v) - 1):
            if v[i] == v[i + 1] and v[i].isalpha():
                out.append(v[i:i + 2])
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    doubles = double_letters(vals)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(doubles) != DOUBLE_COUNT:
        errs.append("identifier double-letter count drifted; update pin")
    if dict(sorted(Counter(doubles).items())) != DOUBLE_HISTOGRAM:
        errs.append("identifier double-letter histogram drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(doubles)).encode()).hexdigest()
    if digest != DOUBLE_SHA256:
        errs.append("identifier double-letter distribution drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzdouble = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
