"""docs_path_check.py name tokens vs DOCS_AUDIT.md anchors parity (#3283)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NAME_COUNT = 159
NAME_SHA256 = "c71abad2dcb25083485b6f51aa1adb52ff8c7a052b07dde69a5c76dbd1912d0f"


def names(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NAME]


def errors(script, doc):
    errs = []
    vals = names(script)
    if len(vals) != NAME_COUNT:
        errs.append(f"name count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != NAME_SHA256:
        errs.append("name list drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = r\n", self.d))


if __name__ == "__main__":
    unittest.main()
