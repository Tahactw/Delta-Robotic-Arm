"""gen_world.py identifier palindromes vs README.md anchors parity (#4278)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
PALINDROME_COUNT = 293
PALINDROMES = ['A', 'E', 'H', 'K', 'R', 'S', 'T', 'W', 'a', 'b', 'c', 'd', 'eye', 'g', 'i', 'j', 'l', 'm', 'n', 'p', 'r', 's', 'sys', 't', 'u', 'v', 'x', 'y', 'z']
PALINDROME_SHA256 = "c151ac47e21294ab7ecaaaec936a66726fed746bcfcc012ecbac04242ce1b453"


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
    pals = [v for v in vals if v == v[::-1]]
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(pals) != PALINDROME_COUNT:
        errs.append("identifier palindrome count drifted; update pin")
    if sorted(set(pals)) != PALINDROMES:
        errs.append("identifier palindrome set drifted; update pin deliberately")
    digest = hashlib.sha256(json.dumps(sorted(pals)).encode()).hexdigest()
    if digest != PALINDROME_SHA256:
        errs.append("identifier palindrome distribution drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nracecar = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
