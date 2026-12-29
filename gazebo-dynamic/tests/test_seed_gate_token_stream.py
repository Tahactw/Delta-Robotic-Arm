"""Static token-stream parity for seed_gate.py vs RUNBOOK.md (issue #3470).

Stdlib-only, no target import/execution, no sim. Analytic/measured
layers in the doc are pinned as written; nothing here re-measures.
"""
import collections
import io
import pathlib
import re
import tokenize

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "seed_gate.py"
DOC = ROOT / "RUNBOOK.md"

EXPECTED_TOTAL = 3546
EXPECTED_HIST = {'COMMENT': 4, 'DEDENT': 69, 'ENDMARKER': 1, 'FSTRING_END': 41, 'FSTRING_MIDDLE': 98, 'FSTRING_START': 41, 'INDENT': 69, 'NAME': 1215, 'NEWLINE': 250, 'NL': 128, 'NUMBER': 73, 'OP': 1412, 'STRING': 145}


def _tokens():
    text = SCRIPT.read_text(encoding="utf-8")
    return list(tokenize.generate_tokens(io.StringIO(text).readline))


def _hist():
    return collections.Counter(tokenize.tok_name[t.type] for t in _tokens())


def test_token_stream_total_and_roots():
    toks = _tokens()
    assert len(toks) == EXPECTED_TOTAL
    assert len({t.type for t in toks}) == 13
    assert len({t.string for t in toks}) == 424
    assert max(len(t.string) for t in toks) == 2384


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
    assert "1.40" in doc
    assert "6/6 verified" in doc
    assert "seed_gate" not in doc
