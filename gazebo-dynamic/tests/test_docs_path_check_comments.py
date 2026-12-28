"""docs_path_check.py comment tokens vs DOCS_AUDIT.md anchors parity (#3133)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COMMENTS = [(1, '#!/usr/bin/env python3'), (19, '# run outputs, not committed')]


def comments(script):
    return [(tok.start[0], tok.string)
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.COMMENT]


def errors(script, doc):
    errs = []
    if comments(script) != COMMENTS:
        errs.append(f"comments drifted: {comments(script)}")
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
        self.assertTrue(errors(self.s + "\n# x\n", self.d))


if __name__ == "__main__":
    unittest.main()
