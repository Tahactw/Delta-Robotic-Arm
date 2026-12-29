"""gen_world.py identifier anagrams vs README.md anchors parity (#4398)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
ANAGRAM_CLASSES = 162
MULTI_CLASSES = 6
ANAGRAM_SHA256 = "db90622a1cd942f3780db4985f52959934ca70952c758bd85dd198f38322f42e"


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
        self.assertTrue(errors(self.s + "\nlisten = silent = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
