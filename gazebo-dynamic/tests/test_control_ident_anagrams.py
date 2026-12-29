"""control.py identifier anagrams vs CONTROL.md anchors parity (#4396)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
ANAGRAM_CLASSES = 182
MULTI_CLASSES = 1
ANAGRAM_SHA256 = "ef32c4540ce8c1051bf812359aa8a103ac490983e1bfe107bbecb699bddbf247"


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
    keys = ["".join(sorted(v.lower())) for v in vals]
    groups = {}
    for v in vals:
        groups.setdefault("".join(sorted(v.lower())), set()).add(v)
    multi = sum(1 for members in groups.values() if len(members) > 1)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(set(keys)) != ANAGRAM_CLASSES or multi != MULTI_CLASSES:
        errs.append("identifier anagram class counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(keys)).encode()).hexdigest()
    if digest != ANAGRAM_SHA256:
        errs.append("identifier anagram distribution drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nlisten = silent = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
