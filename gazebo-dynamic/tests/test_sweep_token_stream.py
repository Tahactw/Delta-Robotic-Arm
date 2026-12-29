"""Static token-stream parity for sweep.py vs THROUGHPUT.md (issue #3471).

Stdlib-only, no target import/execution, no sim. Analytic/measured
layers in the doc are pinned as written; nothing here re-measures.
"""
import collections
import io
import pathlib
import re
import tokenize

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sweep.py"
DOC = ROOT / "THROUGHPUT.md"

EXPECTED_TOTAL = 1708
EXPECTED_HIST = {'COMMENT': 6, 'DEDENT': 24, 'ENDMARKER': 1, 'FSTRING_END': 6, 'FSTRING_MIDDLE': 11, 'FSTRING_START': 6, 'INDENT': 24, 'NAME': 568, 'NEWLINE': 108, 'NL': 74, 'NUMBER': 29, 'OP': 736, 'STRING': 115}


def _tokens():
    text = SCRIPT.read_text(encoding="utf-8")
    return list(tokenize.generate_tokens(io.StringIO(text).readline))


def _hist():
    return collections.Counter(tokenize.tok_name[t.type] for t in _tokens())


def test_token_stream_total_and_roots():
    toks = _tokens()
    assert len(toks) == EXPECTED_TOTAL
    assert len({t.type for t in toks}) == 13
    assert len({t.string for t in toks}) == 274
    assert max(len(t.string) for t in toks) == 2226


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
    assert "12/12" in doc
    assert "10.36" in doc
    assert "0.79%" in doc
    assert "13.0" in doc
