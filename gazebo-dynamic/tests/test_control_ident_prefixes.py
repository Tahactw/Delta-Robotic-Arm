"""control.py identifier prefixes vs CONTROL.md anchors parity (#4186)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
PREFIX_COUNT = 963
DISTINCT_PREFIXES = 149
PREFIX_SHA256 = "f4b33e58c5edbba45c965be0f4b52fbb290e2925179b5316ab44b095f8b60180"
ROOT_COUNT = 149
ROOT_SHA256 = "0457fd38363a7251e725127a2b281eaa4ceb02da83cdae9d9f7b2d2e9847f107"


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
        self.assertTrue(errors(self.s + "\nzzprefix = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
