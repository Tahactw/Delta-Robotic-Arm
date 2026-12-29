"""Static parity contract (#3463): scripts/control.py token-stream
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
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 3184
EXPECTED_DISTINCT_TYPES = 13
EXPECTED_DISTINCT_STRINGS = 365
EXPECTED_MAX_LENGTH = 2294
EXPECTED_ENDMARKER = 1
EXPECTED_ERRORTOKEN = 0
EXPECTED_TYPE_COMMENT = 0
EXPECTED_TYPE_IGNORE = 0
EXPECTED_HISTOGRAM = {'AMPER': 0, 'AMPEREQUAL': 0, 'ASYNC': 0, 'AT': 0, 'ATEQUAL': 0, 'AWAIT': 0, 'CIRCUMFLEX': 0, 'CIRCUMFLEXEQUAL': 0, 'COLON': 0, 'COLONEQUAL': 0, 'COMMA': 0, 'COMMENT': 53, 'DEDENT': 75, 'DOT': 0, 'DOUBLESLASH': 0, 'DOUBLESLASHEQUAL': 0, 'DOUBLESTAR': 0, 'DOUBLESTAREQUAL': 0, 'ELLIPSIS': 0, 'ENCODING': 0, 'ENDMARKER': 1, 'EQEQUAL': 0, 'EQUAL': 0, 'ERRORTOKEN': 0, 'EXCLAMATION': 0, 'FSTRING_END': 3, 'FSTRING_MIDDLE': 3, 'FSTRING_START': 3, 'GREATER': 0, 'GREATEREQUAL': 0, 'INDENT': 75, 'LBRACE': 0, 'LEFTSHIFT': 0, 'LEFTSHIFTEQUAL': 0, 'LESS': 0, 'LESSEQUAL': 0, 'LPAR': 0, 'LSQB': 0, 'MINEQUAL': 0, 'MINUS': 0, 'NAME': 1177, 'NEWLINE': 273, 'NL': 105, 'NOTEQUAL': 0, 'NT_OFFSET': 0, 'NUMBER': 133, 'N_TOKENS': 0, 'OP': 1223, 'PERCENT': 0, 'PERCENTEQUAL': 0, 'PLUS': 0, 'PLUSEQUAL': 0, 'RARROW': 0, 'RBRACE': 0, 'RIGHTSHIFT': 0, 'RIGHTSHIFTEQUAL': 0, 'RPAR': 0, 'RSQB': 0, 'SEMI': 0, 'SLASH': 0, 'SLASHEQUAL': 0, 'SOFT_KEYWORD': 0, 'STAR': 0, 'STAREQUAL': 0, 'STRING': 60, 'TILDE': 0, 'TYPE_COMMENT': 0, 'TYPE_IGNORE': 0, 'VBAR': 0, 'VBAREQUAL': 0}
EXPECTED_FIRST_ROOT = ('STRING', (1, 0), (37, 3), '"""Control upgrade for the Delta pick-and-place robot (issue #5, Agent 2).\n\nPure-stdlib building blocks, wired into the dynamic base on main\n(9589105, gazebo-dynamic/): ``PathSegment`` + ``DropPlanner`` are used by\n``scripts/main.py``; the feedforward / anti-windup / backlash maths here\nis mirrored in ``plugin/DeltaControl.cc`` (same constants), which also\nlogs per-phase torque, saturation, closure and tracking error.\n\n1. ``SCurveProfile`` / ``PathSegment`` -- jerk-limited (7-segment S-curve)\n   rest-to-rest motion with explicit (v, a, j) caps. Duration is *solved*\n   from the caps; a profile swap at fixed duration can raise peak velocity\n   and jerk (measured in CONTROL.md), so caps -- not duration -- are input.\n2. ``gravity_inertia_feedforward`` -- gravity + inertia feedforward torque\n   per upper arm from explicit masses/geometry, so PD feedback is not\n   doing all the work. Approximation, documented below; calibrate the\n   parameters against the integrated dynamic model, do not assume them.\n3. ``TorqueController`` -- PD + feedforward with the 1.40 N*m cap kept\n   exactly, conditional-integration anti-windup, and saturation logging.\n4. ``BacklashCompensator`` -- approach-direction bias of half the deadband.\n   The deadband itself is *not* removed or shrunk (no cheating physics).\n5. ``DropPlanner`` -- per-colour drop-point spread inside the box interior\n   plus a lower release height, so cubes do not stack at one offset point.\n6. ``ActuatorModel`` -- opt-in control realism (issue #56): command\n   delay, deadband, rate limit, first-order actuator lag and encoder\n   quantization between the commanded and applied joint angles, so\n   sim-to-real tuning is measured against a non-ideal actuator.\n   Off by default in main.py; validated seed path unchanged.\n7. ``PhaseLogger`` -- per-phase torque / saturation / closure-error /\n   tracking-error records and summary, for before/after comparison on\n   identical seeds. It only records numbers it is given; verified-sort\n   counts must still come from final cube poses in the simulator.\n\nTheta convention matches ``scripts/kinematics.py``: q = 0 is the upper\narm horizontal pointing radially out, positive q lowers the elbow, so\nthe gravity holding torque is ``-m*g*r*cos(q)`` (negative: gravity\nassists increasing q).\n"""')
EXPECTED_LAST_ROOT = ('ENDMARKER', (489, 0), (489, 0), '')
EXPECTED_ROOTS_SHA256 = "cc130bc076dfb817f624ef0480c476dbe8b4373309f65d65327f86dbec314071"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3184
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
        out += re.findall(r"control token-stream", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"token-stream", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_token_total_and_distinct_exact():
    roots = token_data()
    assert len(roots) == EXPECTED_TOTAL
    assert len({k for k, _, _, _ in roots}) == EXPECTED_DISTINCT_TYPES
    assert len({s for _, _, _, s in roots}) == EXPECTED_DISTINCT_STRINGS
    assert max((len(s) for _, _, _, s in roots), default=0) == EXPECTED_MAX_LENGTH


def test_control_special_counts_exact():
    counts = Counter(k for k, _, _, _ in token_data())
    assert counts.get("ENDMARKER", 0) == EXPECTED_ENDMARKER
    assert counts.get("ERRORTOKEN", 0) == EXPECTED_ERRORTOKEN
    assert counts.get("TYPE_COMMENT", 0) == EXPECTED_TYPE_COMMENT
    assert counts.get("TYPE_IGNORE", 0) == EXPECTED_TYPE_IGNORE


def test_control_histogram_exact():
    counts = Counter(k for k, _, _, _ in token_data())
    assert {t: counts.get(t, 0) for t in ALL_TOKEN_TYPES} == EXPECTED_HISTOGRAM
    assert set(counts) <= set(ALL_TOKEN_TYPES)


def test_control_histogram_sums_to_total():
    assert sum(EXPECTED_HISTOGRAM.values()) == EXPECTED_TOTAL


def test_control_first_and_last_roots_exact():
    roots = token_data()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_control_roots_digest_exact():
    roots = token_data()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_control_positions_sorted():
    roots = token_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_control_doc_token_stream_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(token_data()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
