"""Static token-stream parity for pid_compare.py vs PID.md (issue #3469).

Stdlib-only, no target import/execution, no sim. Analytic/measured
layers in the doc are pinned as written; nothing here re-measures.
"""
import collections
import io
import pathlib
import re
import tokenize

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pid_compare.py"
DOC = ROOT / "PID.md"

EXPECTED_TOTAL = 1674
EXPECTED_HIST = {'COMMENT': 3, 'DEDENT': 18, 'ENDMARKER': 1, 'FSTRING_END': 5, 'FSTRING_MIDDLE': 6, 'FSTRING_START': 5, 'INDENT': 18, 'NAME': 575, 'NEWLINE': 91, 'NL': 57, 'NUMBER': 70, 'OP': 748, 'STRING': 77}


def _tokens():
    text = SCRIPT.read_text(encoding="utf-8")
    return list(tokenize.generate_tokens(io.StringIO(text).readline))


def _hist():
    return collections.Counter(tokenize.tok_name[t.type] for t in _tokens())


def test_token_stream_total_and_roots():
    toks = _tokens()
    assert len(toks) == EXPECTED_TOTAL
    assert len({t.type for t in toks}) == 13
    assert len({t.string for t in toks}) == 279
    assert max(len(t.string) for t in toks) == 1134


def test_token_stream_exact_histogram():
    assert dict(_hist()) == EXPECTED_HIST
    assert sum(EXPECTED_HIST.values()) == EXPECTED_TOTAL


def test_token_stream_zero_classes_pinned():
    hist = _hist()
    for name in ("ERRORTOKEN", "TYPE_COMMENT", "TYPE_IGNORE"):
        assert hist.get(name, 0) == 0
    assert hist["ENDMARKER"] == 1
    assert _tokens()[-1].type == tokenize.ENDMARKER


def test_doc_has_no_token_stream_anchors():
    doc = DOC.read_text(encoding="utf-8")
    # Code-only divergence pinned: the doc documents no token-stream
    # stats, so absence (not invented parity) is the exact state.
    assert not re.search(r"token[-_ ]stream", doc, re.I)
    assert "TOKEN" not in doc
    assert str(EXPECTED_TOTAL) not in doc


def test_doc_parity_anchors_unchanged():
    doc = DOC.read_text(encoding="utf-8")
    assert "kp=8, kd=0.55, ki=1.2" in doc
    assert "hard cap 1.40" in doc
    assert "integral clamp \u00b10.03" in doc
    assert "PD seed 42" in doc and "not claimed" in doc
