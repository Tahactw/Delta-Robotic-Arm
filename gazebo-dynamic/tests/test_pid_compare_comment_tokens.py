"""#3136 pid_compare.py comment-token count/roots vs PID.md anchors (no sim).

Stdlib-only static parity test: tokenize only, target never imported/executed.
bench analytic; PD seed 42 not claimed.
"""
import io
import re
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pid_compare.py"
DOC = ROOT / "PID.md"
EXPECTED_ROWS = [(28, 37, 31, False), (30, 37, 21, False), (59, 55, 20, False)]  # (line, col, length, standalone)


def comment_rows():
    data = SCRIPT.read_bytes()
    lines = data.decode().splitlines()
    rows = []
    for tok in tokenize.tokenize(io.BytesIO(data).readline):
        if tok.type != tokenize.COMMENT:
            continue
        standalone = lines[tok.start[0] - 1][: tok.start[1]].strip() == ""
        rows.append((tok.start[0], tok.start[1], len(tok.string), standalone, tok.string))
    return rows


class PidCompareCommentTokens(unittest.TestCase):
    def test_exact_count_and_rows(self):
        rows = comment_rows()
        self.assertEqual(len(rows), 3)
        self.assertEqual([r[:4] for r in rows], EXPECTED_ROWS)

    def test_standalone_inline_roots(self):
        rows = comment_rows()
        self.assertEqual(sum(1 for r in rows if r[3]), 0)
        self.assertEqual(sum(1 for r in rows if not r[3]), 3)

    def test_marker_and_max_length_roots(self):
        rows = comment_rows()
        markers = [r for r in rows if re.search(r"\b(TODO|FIXME|XXX|HACK)\b", r[4])]
        self.assertEqual(len(markers), 0)
        self.assertEqual(max(len(r[4]) for r in rows), 31)

    def test_doc_has_no_comment_token_anchors(self):
        doc = DOC.read_text()
        self.assertEqual(len(re.findall(r"comment-token|comment token", doc, re.I)), 0)
        self.assertEqual(len(re.findall(r"\bcomment", doc, re.I)), 0)
        self.assertEqual(len(re.findall(r"\b(TODO|FIXME|XXX|HACK)\b", doc)), 0)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text()
        for anchor in ["kp=8, kd=0.55, ki=1.2", "integral clamp ±0.03", "hard cap 1.40", "PD seed 42", "not claimed"]:
            self.assertIn(anchor, doc)


if __name__ == "__main__":
    unittest.main()
