"""Static parity contract (#3464): scripts/kinematics.py token-stream
count/roots vs documented token-stream anchors.

Pins exact Python 3.12 tokenize.generate_tokens stats: total tokens,
distinct token types, distinct token strings, max token-string length,
ENDMARKER / ERRORTOKEN / TYPE_COMMENT / TYPE_IGNORE counts (zeros pinned
explicitly), the exact type histogram with every absent token type pinned
zero, first/last token roots, a SHA-256 digest of the full ordered
(type, start, end, string) root stream, and documented ``token-stream``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``token-stream`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import hashlib
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 676
EXPECTED_DISTINCT_TYPES = 13
EXPECTED_DISTINCT_STRINGS = 131
EXPECTED_MAX_LENGTH = 327
EXPECTED_ENDMARKER = 1
EXPECTED_ERRORTOKEN = 0
EXPECTED_TYPE_COMMENT = 0
EXPECTED_TYPE_IGNORE = 0
EXPECTED_HISTOGRAM = {'AMPER': 0, 'AMPEREQUAL': 0, 'ASYNC': 0, 'AT': 0, 'ATEQUAL': 0, 'AWAIT': 0, 'CIRCUMFLEX': 0, 'CIRCUMFLEXEQUAL': 0, 'COLON': 0, 'COLONEQUAL': 0, 'COMMA': 0, 'COMMENT': 7, 'DEDENT': 6, 'DOT': 0, 'DOUBLESLASH': 0, 'DOUBLESLASHEQUAL': 0, 'DOUBLESTAR': 0, 'DOUBLESTAREQUAL': 0, 'ELLIPSIS': 0, 'ENCODING': 0, 'ENDMARKER': 1, 'EQEQUAL': 0, 'EQUAL': 0, 'ERRORTOKEN': 0, 'EXCLAMATION': 0, 'FSTRING_END': 5, 'FSTRING_MIDDLE': 6, 'FSTRING_START': 5, 'GREATER': 0, 'GREATEREQUAL': 0, 'INDENT': 6, 'LBRACE': 0, 'LEFTSHIFT': 0, 'LEFTSHIFTEQUAL': 0, 'LESS': 0, 'LESSEQUAL': 0, 'LPAR': 0, 'LSQB': 0, 'MINEQUAL': 0, 'MINUS': 0, 'NAME': 228, 'NEWLINE': 43, 'NL': 5, 'NOTEQUAL': 0, 'NT_OFFSET': 0, 'NUMBER': 47, 'N_TOKENS': 0, 'OP': 315, 'PERCENT': 0, 'PERCENTEQUAL': 0, 'PLUS': 0, 'PLUSEQUAL': 0, 'RARROW': 0, 'RBRACE': 0, 'RIGHTSHIFT': 0, 'RIGHTSHIFTEQUAL': 0, 'RPAR': 0, 'RSQB': 0, 'SEMI': 0, 'SLASH': 0, 'SLASHEQUAL': 0, 'SOFT_KEYWORD': 0, 'STAR': 0, 'STAREQUAL': 0, 'STRING': 2, 'TILDE': 0, 'TYPE_COMMENT': 0, 'TYPE_IGNORE': 0, 'VBAR': 0, 'VBAREQUAL': 0}
EXPECTED_FIRST_ROOT = ('NAME', (1, 0), (1, 6), 'import')
EXPECTED_LAST_ROOT = ('ENDMARKER', (53, 0), (53, 0), '')
EXPECTED_ROOTS_SHA256 = "84ade33afb423b87dcb57bfff4c8a24c238b06258cae480c73596fd7fdf544d6"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 676
ALL_TOKEN_TYPES = ['AMPER', 'AMPEREQUAL', 'ASYNC', 'AT', 'ATEQUAL', 'AWAIT', 'CIRCUMFLEX', 'CIRCUMFLEXEQUAL', 'COLON', 'COLONEQUAL', 'COMMA', 'COMMENT', 'DEDENT', 'DOT', 'DOUBLESLASH', 'DOUBLESLASHEQUAL', 'DOUBLESTAR', 'DOUBLESTAREQUAL', 'ELLIPSIS', 'ENCODING', 'ENDMARKER', 'EQEQUAL', 'EQUAL', 'ERRORTOKEN', 'EXCLAMATION', 'FSTRING_END', 'FSTRING_MIDDLE', 'FSTRING_START', 'GREATER', 'GREATEREQUAL', 'INDENT', 'LBRACE', 'LEFTSHIFT', 'LEFTSHIFTEQUAL', 'LESS', 'LESSEQUAL', 'LPAR', 'LSQB', 'MINEQUAL', 'MINUS', 'NAME', 'NEWLINE', 'NL', 'NOTEQUAL', 'NT_OFFSET', 'NUMBER', 'N_TOKENS', 'OP', 'PERCENT', 'PERCENTEQUAL', 'PLUS', 'PLUSEQUAL', 'RARROW', 'RBRACE', 'RIGHTSHIFT', 'RIGHTSHIFTEQUAL', 'RPAR', 'RSQB', 'SEMI', 'SLASH', 'SLASHEQUAL', 'SOFT_KEYWORD', 'STAR', 'STAREQUAL', 'STRING', 'TILDE', 'TYPE_COMMENT', 'TYPE_IGNORE', 'VBAR', 'VBAREQUAL']


def token_data():
    src = SCRIPT.read_text()
    toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    return [(tokenize.tok_name[t.type], t.start, t.end, t.string) for t in toks]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics token-stream", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"token-stream", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_token_total_and_distinct_exact():
    roots = token_data()
    assert len(roots) == EXPECTED_TOTAL
    assert len({k for k, _, _, _ in roots}) == EXPECTED_DISTINCT_TYPES
    assert len({s for _, _, _, s in roots}) == EXPECTED_DISTINCT_STRINGS
    assert max((len(s) for _, _, _, s in roots), default=0) == EXPECTED_MAX_LENGTH


def test_kinematics_special_counts_exact():
    counts = Counter(k for k, _, _, _ in token_data())
    assert counts.get("ENDMARKER", 0) == EXPECTED_ENDMARKER
    assert counts.get("ERRORTOKEN", 0) == EXPECTED_ERRORTOKEN
    assert counts.get("TYPE_COMMENT", 0) == EXPECTED_TYPE_COMMENT
    assert counts.get("TYPE_IGNORE", 0) == EXPECTED_TYPE_IGNORE


def test_kinematics_histogram_exact():
    counts = Counter(k for k, _, _, _ in token_data())
    assert {t: counts.get(t, 0) for t in ALL_TOKEN_TYPES} == EXPECTED_HISTOGRAM
    assert set(counts) <= set(ALL_TOKEN_TYPES)


def test_kinematics_histogram_sums_to_total():
    assert sum(EXPECTED_HISTOGRAM.values()) == EXPECTED_TOTAL


def test_kinematics_first_and_last_roots_exact():
    roots = token_data()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_kinematics_roots_digest_exact():
    roots = token_data()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_kinematics_positions_sorted():
    roots = token_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_kinematics_doc_token_stream_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(token_data()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
