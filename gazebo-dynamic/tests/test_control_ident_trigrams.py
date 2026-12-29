"""control.py identifier trigrams vs CONTROL.md anchors parity (#4156)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
TRIGRAM_COUNT = 961
DISTINCT_TRIGRAMS = 881
TRIGRAM_SHA256 = "96e99f35c77d882504791501eee968755c6007db3d80bb9cf91683bc070d8e59"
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
    trigrams = [f"{vals[i]} {vals[i + 1]} {vals[i + 2]}"
                for i in range(len(vals) - 2)]
    roots = sorted({t.split()[0] for t in trigrams})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(trigrams) != TRIGRAM_COUNT or len(set(trigrams)) != DISTINCT_TRIGRAMS:
        errs.append("identifier trigram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(trigrams)).encode()).hexdigest()
    if digest != TRIGRAM_SHA256:
        errs.append("identifier trigram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier trigram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier trigram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_trigram = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
