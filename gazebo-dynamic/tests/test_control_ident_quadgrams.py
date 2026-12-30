"""control.py identifier quadgrams vs CONTROL.md anchors parity (#4246)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
QUADGRAM_COUNT = 960
DISTINCT_QUADGRAMS = 932
QUADGRAM_SHA256 = "344fec0012031914fff16819cf4c479c89ba1609dab113efc699d3dfffcf4a11"
ROOT_COUNT = 183
ROOT_SHA256 = "395bfe1f1ce29f699b7e54f6219217821d04701dec261e9d67231d8d75e2640e"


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
    quads = [" ".join(vals[i:i + 4]) for i in range(len(vals) - 3)]
    roots = sorted({q.split()[0] for q in quads})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(quads) != QUADGRAM_COUNT or len(set(quads)) != DISTINCT_QUADGRAMS:
        errs.append("identifier quadgram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(quads)).encode()).hexdigest()
    if digest != QUADGRAM_SHA256:
        errs.append("identifier quadgram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier quadgram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier quadgram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_quad = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
