"""Static parity contract (#3130): scripts/control.py comment-token count/roots vs CONTROL.md control comment-token anchors.

Pins the exact tokenize COMMENT token count in control.py, the
standalone/inline split (standalone = only whitespace before
the comment on its line), the TODO/FIXME/XXX/HACK marker count
(pinned explicitly, zero included), the maximum comment-token
length, the exact count of the documented "control comment-token"
anchor phrase in CONTROL.md (the documented set, empty when that
count is zero), and the exact comment-token / comment token
occurrence counts in CONTROL.md. Stdlib only; parsed as text via
tokenize, the target script is never imported or executed.
"""
import io
import re
import tokenize
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL_COUNT = 53
EXPECTED_STANDALONE_COUNT = 38
EXPECTED_INLINE_COUNT = 15
EXPECTED_MARKER_COUNT = 0
EXPECTED_MAX_COMMENT_LENGTH = 76
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_COMMENT_TOKEN_COUNT = 0
EXPECTED_DOC_COMMENT_TOKEN_SPACED_COUNT = 0


def comment_tokens():
    text = SCRIPT.read_text()
    return [t for t in tokenize.generate_tokens(io.StringIO(text).readline)
            if t.type == tokenize.COMMENT]


def test_control_comment_token_total_count_exact():
    assert len(comment_tokens()) == EXPECTED_TOTAL_COUNT


def test_control_comment_token_standalone_count_exact():
    lines = SCRIPT.read_text().splitlines()
    count = sum(1 for t in comment_tokens()
                if lines[t.start[0] - 1][:t.start[1]].strip() == "")
    assert count == EXPECTED_STANDALONE_COUNT


def test_control_comment_token_inline_count_exact():
    lines = SCRIPT.read_text().splitlines()
    count = sum(1 for t in comment_tokens()
                if lines[t.start[0] - 1][:t.start[1]].strip() != "")
    assert count == EXPECTED_INLINE_COUNT


def test_control_comment_token_marker_count_exact():
    count = sum(1 for t in comment_tokens()
                if re.search(r"\b(TODO|FIXME|XXX|HACK)\b", t.string))
    assert count == EXPECTED_MARKER_COUNT


def test_control_comment_token_max_length_exact():
    longest = max((len(t.string) for t in comment_tokens()), default=0)
    assert longest == EXPECTED_MAX_COMMENT_LENGTH


def test_control_doc_comment_token_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"control comment-token", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_control_doc_comment_token_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"comment-token", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMMENT_TOKEN_COUNT


def test_control_doc_comment_token_spaced_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"comment token", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMMENT_TOKEN_SPACED_COUNT
