"""Static parity contract (#3465): scripts/vision.py token-stream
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 4767
EXPECTED_DISTINCT_TYPES = 10
EXPECTED_DISTINCT_STRINGS = 505
EXPECTED_MAX_LENGTH = 2545
EXPECTED_ENDMARKER = 1
EXPECTED_ERRORTOKEN = 0
EXPECTED_TYPE_COMMENT = 0
EXPECTED_TYPE_IGNORE = 0
EXPECTED_HISTOGRAM = {'AMPER': 0, 'AMPEREQUAL': 0, 'ASYNC': 0, 'AT': 0, 'ATEQUAL': 0, 'AWAIT': 0, 'CIRCUMFLEX': 0, 'CIRCUMFLEXEQUAL': 0, 'COLON': 0, 'COLONEQUAL': 0, 'COMMA': 0, 'COMMENT': 69, 'DEDENT': 93, 'DOT': 0, 'DOUBLESLASH': 0, 'DOUBLESLASHEQUAL': 0, 'DOUBLESTAR': 0, 'DOUBLESTAREQUAL': 0, 'ELLIPSIS': 0, 'ENCODING': 0, 'ENDMARKER': 1, 'EQEQUAL': 0, 'EQUAL': 0, 'ERRORTOKEN': 0, 'EXCLAMATION': 0, 'FSTRING_END': 0, 'FSTRING_MIDDLE': 0, 'FSTRING_START': 0, 'GREATER': 0, 'GREATEREQUAL': 0, 'INDENT': 93, 'LBRACE': 0, 'LEFTSHIFT': 0, 'LEFTSHIFTEQUAL': 0, 'LESS': 0, 'LESSEQUAL': 0, 'LPAR': 0, 'LSQB': 0, 'MINEQUAL': 0, 'MINUS': 0, 'NAME': 1569, 'NEWLINE': 342, 'NL': 169, 'NOTEQUAL': 0, 'NT_OFFSET': 0, 'NUMBER': 225, 'N_TOKENS': 0, 'OP': 2016, 'PERCENT': 0, 'PERCENTEQUAL': 0, 'PLUS': 0, 'PLUSEQUAL': 0, 'RARROW': 0, 'RBRACE': 0, 'RIGHTSHIFT': 0, 'RIGHTSHIFTEQUAL': 0, 'RPAR': 0, 'RSQB': 0, 'SEMI': 0, 'SLASH': 0, 'SLASHEQUAL': 0, 'SOFT_KEYWORD': 0, 'STAR': 0, 'STAREQUAL': 0, 'STRING': 190, 'TILDE': 0, 'TYPE_COMMENT': 0, 'TYPE_IGNORE': 0, 'VBAR': 0, 'VBAREQUAL': 0}
EXPECTED_FIRST_ROOT = ('STRING', (1, 0), (44, 3), '"""Overhead-camera vision: robust colour detection, multi-object tracking,\nand measured detection quality.\n\nCamera (gazebo-dynamic base, #3): pose (-0.55, 0, 1.05), pitch 90 deg\n(looking straight down), 640x480, hfov 1.15 rad, 40 mm cubes with\ncube-top z=0.22. Calibration is analytic (intrinsics from FOV,\nextrinsics from pose) and matches the inline detector it replaces in\nmain.py exactly: x = CAMX - (v-240)*SCALE, y = -(u-320)*SCALE with\nSCALE = (1.05-0.22)/F. Verified against ground truth only for scoring.\n\nPipeline (issue #4 upgrade):\n  1. ``detect`` -- HSV colour blobs with lighting-tolerant floors (or\n     ranges built from labelled samples by ``build_hsv_ranges``), plus a\n     shape/size gate per blob: equivalent side in mm, rotated-rectangle\n     aspect and extent, solidity. Non-cube / wrong-size blobs are\n     rejected; two same-colour cubes merged into one blob are reported\n     once with ``merged=True`` instead of being silently dropped or\n     assigned to a single track. Edge-of-frame blobs are kept with\n     ``partial=True`` and lower confidence.\n  2. ``Tracker`` -- persistent IDs with constant-velocity prediction and\n     *global* nearest-neighbour assignment (all track/detection pairs\n     sorted by predicted distance, so detection order cannot steal a\n     track). Tracks coast through brief occlusion (``max_coast_s``),\n     then expire and are counted as dropped; velocity comes from a\n     least-squares fit over the recent history with no hard-coded belt\n     direction clamp, so higher belt speeds and lateral motion work.\n  3. Metrics -- ``evaluate_detections`` (precision/recall, position\n     error in mm vs ground truth), ``count_id_switches``, and\n     ``RunMetrics`` (latency, dropped tracks, per-run summary dict) so a\n     run logs measured numbers, never invented ones.\n\nCamera realism (issue #55): ``apply_camera_realism`` models the\ndegradations a real overhead camera adds -- exposure/gamma shift,\nvignetting, optical blur and sensor noise -- deterministically from\na seed, so robustness runs are repeatable in CI and seed gates can\nbe re-run under realistic imaging without touching the detector.\nIt is opt-in (``--vision-realism`` / ``VISION_REALISM=1`` in main.py);\nthe validated seed 7/42 path is byte-identical when off.\n\nThe public API used by ``main.py`` is unchanged: ``detect(frame_bgr)``\nreturns dicts with color/u/v/x/y/area/bbox (plus the new fields),\n``Tracker.update(dets, t)`` returns track dicts with\nid/color/x/y/vx/vy/hits, and ``Tracker.predict(track, t)`` extrapolates.\n"""')
EXPECTED_LAST_ROOT = ('ENDMARKER', (627, 0), (627, 0), '')
EXPECTED_ROOTS_SHA256 = "f2a95820a16ecc725e1ad9667afbf93c60e04d0f0ae062f20a2a4b678efbe1c2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 4767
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
        out += re.findall(r"vision token-stream", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"token-stream", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_token_total_and_distinct_exact():
    roots = token_data()
    assert len(roots) == EXPECTED_TOTAL
    assert len({k for k, _, _, _ in roots}) == EXPECTED_DISTINCT_TYPES
    assert len({s for _, _, _, s in roots}) == EXPECTED_DISTINCT_STRINGS
    assert max((len(s) for _, _, _, s in roots), default=0) == EXPECTED_MAX_LENGTH


def test_vision_special_counts_exact():
    counts = Counter(k for k, _, _, _ in token_data())
    assert counts.get("ENDMARKER", 0) == EXPECTED_ENDMARKER
    assert counts.get("ERRORTOKEN", 0) == EXPECTED_ERRORTOKEN
    assert counts.get("TYPE_COMMENT", 0) == EXPECTED_TYPE_COMMENT
    assert counts.get("TYPE_IGNORE", 0) == EXPECTED_TYPE_IGNORE


def test_vision_histogram_exact():
    counts = Counter(k for k, _, _, _ in token_data())
    assert {t: counts.get(t, 0) for t in ALL_TOKEN_TYPES} == EXPECTED_HISTOGRAM
    assert set(counts) <= set(ALL_TOKEN_TYPES)


def test_vision_histogram_sums_to_total():
    assert sum(EXPECTED_HISTOGRAM.values()) == EXPECTED_TOTAL


def test_vision_first_and_last_roots_exact():
    roots = token_data()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_vision_roots_digest_exact():
    roots = token_data()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_vision_positions_sorted():
    roots = token_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_vision_doc_token_stream_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(token_data()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
