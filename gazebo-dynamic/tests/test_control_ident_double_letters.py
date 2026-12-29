"""control.py identifier double letters vs CONTROL.md anchors parity (#4306)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DOUBLE_COUNT = 123
DOUBLE_HISTOGRAM = {'cc': 8, 'dd': 6, 'ee': 7, 'ff': 13, 'gg': 1, 'jj': 2, 'll': 6, 'mm': 1, 'nn': 1, 'pp': 31, 'rr': 32, 'ss': 15}
DOUBLE_SHA256 = "11f7fa7c0bff342695445addc813834ff6b9a0f0992a4a7c9447c81e04681e94"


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
        self.assertTrue(errors(self.s + "\nzzdouble = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
