"""control.py identifier palindromes vs CONTROL.md anchors parity (#4276)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
PALINDROME_COUNT = 109
PALINDROMES = ['_', 'a', 'b', 'c', 'd', 'i', 'j', 'jj', 'p', 'pop', 'q', 's', 't', 'u', 'v', 'x', 'y']
PALINDROME_SHA256 = "061b3d08724df57061d496b474821a6f9798bdbab5b690585c79acb29f80bdbe"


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
        self.assertTrue(errors(self.s + "\nracecar = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
