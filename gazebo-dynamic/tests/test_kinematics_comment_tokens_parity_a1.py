"""Static parity contract (#3131): scripts/kinematics.py comment-token count/roots vs KINEMATICS_NOTES.md kinematics comment-token anchors.

Pins the exact tokenize COMMENT token count in kinematics.py, the
standalone/inline split (standalone = only whitespace before
the comment on its line), the TODO/FIXME/XXX/HACK marker count
(pinned explicitly, zero included), the maximum comment-token
length, the exact count of the documented "kinematics comment-token"
anchor phrase in KINEMATICS_NOTES.md (the documented set, empty when that
count is zero), and the exact comment-token / comment token
occurrence counts in KINEMATICS_NOTES.md. Stdlib only; parsed as text via
tokenize, the target script is never imported or executed.
"""
import io
import re
import tokenize
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TOTAL_COUNT = 7
EXPECTED_STANDALONE_COUNT = 5
EXPECTED_INLINE_COUNT = 2
EXPECTED_MARKER_COUNT = 0
EXPECTED_MAX_COMMENT_LENGTH = 82
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_COMMENT_TOKEN_COUNT = 0
EXPECTED_DOC_COMMENT_TOKEN_SPACED_COUNT = 0


def comment_tokens():
    text = SCRIPT.read_text()
    return [t for t in tokenize.generate_tokens(io.StringIO(text).readline)
            if t.type == tokenize.COMMENT]


def test_kinematics_comment_token_total_count_exact():
    assert len(comment_tokens()) == EXPECTED_TOTAL_COUNT


def test_kinematics_comment_token_standalone_count_exact():
    lines = SCRIPT.read_text().splitlines()
    count = sum(1 for t in comment_tokens()
                if lines[t.start[0] - 1][:t.start[1]].strip() == "")
    assert count == EXPECTED_STANDALONE_COUNT


def test_kinematics_comment_token_inline_count_exact():
    lines = SCRIPT.read_text().splitlines()
    count = sum(1 for t in comment_tokens()
                if lines[t.start[0] - 1][:t.start[1]].strip() != "")
    assert count == EXPECTED_INLINE_COUNT


def test_kinematics_comment_token_marker_count_exact():
    count = sum(1 for t in comment_tokens()
                if re.search(r"\b(TODO|FIXME|XXX|HACK)\b", t.string))
    assert count == EXPECTED_MARKER_COUNT


def test_kinematics_comment_token_max_length_exact():
    longest = max((len(t.string) for t in comment_tokens()), default=0)
    assert longest == EXPECTED_MAX_COMMENT_LENGTH


def test_kinematics_doc_comment_token_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"kinematics comment-token", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_kinematics_doc_comment_token_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"comment-token", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMMENT_TOKEN_COUNT


def test_kinematics_doc_comment_token_spaced_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"comment token", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMMENT_TOKEN_SPACED_COUNT
