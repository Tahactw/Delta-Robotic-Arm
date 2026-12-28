"""Static parity contract (#3345): scripts/vision.py string-token
count/roots vs documented string-token anchors.

Pins exact tokenize STRING tokens (f-string FSTRING_* tokens excluded;
prefix = lowercased letters before opening quote, '' = none; quote =
opening quote sequence): total/distinct/singletons, prefix counts
(absent classes pinned zero), quote counts (absent classes pinned
zero), top repeated tokens (count>=2, count desc, token asc, max 10),
positions/roots in source order, and documented ``string-token``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``string-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 190
EXPECTED_DISTINCT = 72
EXPECTED_SINGLETONS = 39
EXPECTED_PREFIXES = {'': 190, 'r': 0, 'b': 0, 'f': 0, 'u': 0, 'rb': 0, 'br': 0, 'rf': 0, 'fr': 0, 'ur': 0, 'ru': 0}
EXPECTED_QUOTES = {'"': 174, "'": 0, '"""': 16, "'''": 0}
EXPECTED_TOP_REPEATED = [('"x"', 19), ('"y"', 17), ('"color"', 15), ('"hits"', 7), ('"vx"', 7), ('"hist"', 5), ('"last_t"', 5), ('"merged"', 5), ('"missed"', 5), ('"bbox"', 4)]
EXPECTED_POSITIONS = [(1, 0), (69, 4), (70, 4), (71, 4), (98, 4), (110, 4), (122, 4), (135, 4), (144, 4), (176, 4), (192, 4), (204, 25), (234, 4), (237, 65), (242, 12), (242, 30), (242, 48), (243, 12), (247, 4), (290, 23), (292, 24), (292, 41), (293, 24), (293, 41), (301, 23), (301, 55), (303, 40), (304, 43), (305, 43), (309, 44), (310, 40), (315, 24), (315, 40), (315, 48), (315, 56), (315, 64), (316, 24), (316, 38), (317, 24), (317, 50), (318, 24), (319, 24), (324, 4), (335, 4), (355, 22), (355, 36), (355, 52), (356, 22), (356, 46), (357, 22), (362, 36), (368, 22), (369, 22), (370, 31), (372, 31), (378, 18), (391, 11), (391, 21), (395, 47), (396, 19), (406, 21), (406, 36), (408, 41), (408, 54), (422, 19), (422, 40), (422, 48), (423, 19), (423, 44), (426, 35), (427, 30), (427, 40), (428, 34), (429, 34), (429, 48), (429, 65), (430, 44), (431, 31), (432, 27), (434, 19), (434, 38), (440, 16), (440, 36), (440, 47), (441, 16), (441, 23), (441, 29), (441, 36), (442, 16), (442, 39), (443, 16), (443, 31), (443, 39), (444, 16), (444, 29), (444, 40), (445, 16), (445, 27), (445, 33), (445, 44), (445, 50), (445, 64), (447, 23), (451, 20), (452, 18), (452, 28), (452, 43), (452, 53), (455, 47), (460, 4), (480, 14), (480, 42), (487, 16), (487, 28), (487, 55), (489, 16), (489, 32), (489, 41), (489, 50), (490, 16), (490, 31), (490, 38), (490, 48), (491, 32), (491, 61), (493, 37), (494, 16), (494, 32), (494, 39), (494, 45), (494, 52), (494, 58), (495, 16), (495, 34), (495, 44), (504, 4), (511, 43), (515, 17), (515, 31), (517, 32), (517, 41), (517, 49), (517, 58), (532, 8), (532, 18), (532, 28), (533, 8), (534, 8), (535, 8), (536, 8), (537, 8), (538, 8), (544, 4), (557, 21), (557, 36), (559, 36), (559, 46), (559, 54), (559, 64), (561, 42), (561, 52), (576, 4), (596, 26), (597, 26), (598, 26), (599, 30), (600, 18), (601, 45), (602, 24), (603, 38), (603, 46), (603, 57), (604, 38), (604, 45), (604, 51), (604, 58), (605, 38), (605, 47), (610, 12), (611, 12), (612, 12), (613, 12), (613, 27), (613, 42), (614, 12), (615, 12), (618, 12), (619, 12), (622, 12), (625, 16)]
EXPECTED_ROOTS = ['"""Overhead-camera vision: robust colour detection, multi-object tracking,\nand measured detection quality.\n\nCamera (gazebo-dynamic base, #3): pose (-0.55, 0, 1.05), pitch 90 deg\n(looking straight down), 640x480, hfov 1.15 rad, 40 mm cubes with\ncube-top z=0.22. Calibration is analytic (intrinsics from FOV,\nextrinsics from pose) and matches the inline detector it replaces in\nmain.py exactly: x = CAMX - (v-240)*SCALE, y = -(u-320)*SCALE with\nSCALE = (1.05-0.22)/F. Verified against ground truth only for scoring.\n\nPipeline (issue #4 upgrade):\n  1. ``detect`` -- HSV colour blobs with lighting-tolerant floors (or\n     ranges built from labelled samples by ``build_hsv_ranges``), plus a\n     shape/size gate per blob: equivalent side in mm, rotated-rectangle\n     aspect and extent, solidity. Non-cube / wrong-size blobs are\n     rejected; two same-colour cubes merged into one blob are reported\n     once with ``merged=True`` instead of being silently dropped or\n     assigned to a single track. Edge-of-frame blobs are kept with\n     ``partial=True`` and lower confidence.\n  2. ``Tracker`` -- persistent IDs with constant-velocity prediction and\n     *global* nearest-neighbour assignment (all track/detection pairs\n     sorted by predicted distance, so detection order cannot steal a\n     track). Tracks coast through brief occlusion (``max_coast_s``),\n     then expire and are counted as dropped; velocity comes from a\n     least-squares fit over the recent history with no hard-coded belt\n     direction clamp, so higher belt speeds and lateral motion work.\n  3. Metrics -- ``evaluate_detections`` (precision/recall, position\n     error in mm vs ground truth), ``count_id_switches``, and\n     ``RunMetrics`` (latency, dropped tracks, per-run summary dict) so a\n     run logs measured numbers, never invented ones.\n\nCamera realism (issue #55): ``apply_camera_realism`` models the\ndegradations a real overhead camera adds -- exposure/gamma shift,\nvignetting, optical blur and sensor noise -- deterministically from\na seed, so robustness runs are repeatable in CI and seed gates can\nbe re-run under realistic imaging without touching the detector.\nIt is opt-in (``--vision-realism`` / ``VISION_REALISM=1`` in main.py);\nthe validated seed 7/42 path is byte-identical when off.\n\nThe public API used by ``main.py`` is unchanged: ``detect(frame_bgr)``\nreturns dicts with color/u/v/x/y/area/bbox (plus the new fields),\n``Tracker.update(dets, t)`` returns track dicts with\nid/color/x/y/vx/vy/hits, and ``Tracker.predict(track, t)`` extrapolates.\n"""', '"red"', '"green"', '"blue"', '"""Projected pixel area of one cube (top + camera-facing side)\n    whose centroid is at world x. Side-face image length is the\n    vertical 40 mm edge projected at the top/bottom planes."""', '"""Ray through pixel (u, v) intersected with plane z. Camera looks\n    -Z; signs verified in the calibration check (see README)."""', '"""Inverse of pixel_to_world (for synthetic frames / overlays)."""', '"""Median hue and spread on the OpenCV 0-179 hue circle."""', '"""Build HSV ranges from labelled samples.\n\n    ``samples``: {color: [(h, s, v), ...]} measured on known cubes (see\n    the calibration procedure in pickplace/README.md). Hue band is the\n    circular centre +/- (90th-percentile spread + margin); saturation\n    and value floors sit below the dimmest sample so lighting falloff\n    does not lose the blob. Red-style wrap across 0/179 is handled.\n    Colors with no samples keep the built-in default ranges.\n    """', '"""Read HSV triples at [(u, v), ...] pixel points of a BGR frame."""', '"""Return a deterministically degraded copy of a BGR frame.\n\n    Models, in optical order: exposure/gamma (lighting + sensor\n    response), vignetting (lens falloff toward the corners), blur\n    (optics / motion), and additive Gaussian sensor noise. Same seed\n    + same frame -> identical output, so a realism run is exactly\n    repeatable; different seeds give independent noise realisations\n    for robustness sweeps. Defaults are mild: a real cube must still\n    be detectable (covered by tests), the point is measuring how\n    detection quality degrades, not breaking it.\n    """', '"frame_bgr is None"', '"""Size/shape estimates for one contour (cube-top plane)."""', '"inf"', '"side_m"', '"aspect"', '"extent"', '"solidity"', '"""Return cube detections from a BGR frame.\n\n    Each detection: {color, u, v, x, y, area, bbox, side_m, aspect,\n    extent, solidity, confidence, partial, merged}. ``merged`` blobs\n    (two same-colour cubes touching) are returned for logging/metrics\n    but must not be assigned to a single track -- ``Tracker`` skips\n    them and coasts the existing tracks instead.\n    """', '"m00"', '"m10"', '"m00"', '"m01"', '"m00"', '"side_m"', '"side_m"', '"aspect"', '"extent"', '"solidity"', '"extent"', '"aspect"', '"color"', '"u"', '"v"', '"x"', '"y"', '"area"', '"bbox"', '"partial"', '"merged"', '"adapted"', '"confidence"', '"""detect() plus measured latency in milliseconds."""', '"""Persistent-ID multi-cube tracker.\n\n    Constant-velocity prediction, global assignment by predicted\n    distance (same colour only), occlusion coasting up to\n    ``max_coast_s``, then expiry counted in ``stats[\'dropped\']``.\n    IDs are never reused. ``initial_vx`` is the known belt-direction\n    prior used until the velocity fit has enough history; the fit\n    itself is unclamped by direction (only a sanity speed cap), so\n    faster belts and lateral drift are tracked as measured.\n    """', '"created"', '"confirmed"', '"dropped"', '"dropped_tentative"', '"merged_skipped"', '"assignments"', '"last_t"', '"last_t"', '"hits"', '"dropped"', '"dropped_tentative"', '"hist"', '"vx"', '"vy"', '"merged"', '"merged_skipped"', '"color"', '"color"', '"x"', '"y"', '"hist"', '"x"', '"y"', '"hist"', '"hist"', '"hits"', '"x"', '"y"', '"hits"', '"u"', '"v"', '"bbox"', '"hits"', '"confirmed"', '"assignments"', '"missed"', '"missed"', '"id"', '"color"', '"color"', '"x"', '"x"', '"y"', '"y"', '"vx"', '"vy"', '"hist"', '"x"', '"y"', '"last_t"', '"hits"', '"missed"', '"u"', '"u"', '"v"', '"v"', '"bbox"', '"bbox"', '"created"', '"last_t"', '"x"', '"vx"', '"y"', '"vy"', '"hits"', '"""Pick target for the expected colour, or None to keep waiting.\n\n    Primary path: a confirmed track whose *predicted* position at\n    ``t`` is in the pick window and which was seen within\n    ``max_age_s``. Prediction + age replace the old ``missed == 0``\n    requirement: a cube first seen at the window after a blind pick\n    move, or whose blob is briefly merged/rejected at the window,\n    must not starve selection while it crosses the camera edge\n    (the view ends at x~-0.15, so the usable window is ~0.4 s of\n    belt travel). Fallback, only when no confirmed track qualifies:\n    the largest-x raw detection of the colour in the window -- the\n    pre-tracker base behaviour that sorted 6/6 -- so selection is\n    never stricter than the proven detector. Same-colour cubes are\n    spaced far wider than the view, so largest-x is unambiguous.\n    Returns {color, x, y, vx, track_id, source} with source\n    \'track\' or \'detection\'; vx is None when unmeasured.\n    """', '"color"', '"last_t"', '"vx"', '"hits"', '"vx"', '"color"', '"x"', '"y"', '"vx"', '"track_id"', '"id"', '"source"', '"track"', '"color"', '"x"', '"x"', '"color"', '"x"', '"x"', '"y"', '"y"', '"vx"', '"track_id"', '"source"', '"detection"', '"""Precision/recall and position error vs ground-truth cube poses.\n\n    ``ground_truth``: [{color, x, y}, ...]. A detection matches the\n    nearest unmatched same-colour truth within ``max_dist_m``; merged\n    blobs count as neither true nor false positives (they are logged\n    separately) so overlap cannot inflate or hide errors.\n    """', '"merged"', '"color"', '"color"', '"x"', '"x"', '"y"', '"y"', '"tp"', '"fp"', '"fn"', '"precision"', '"recall"', '"pos_error_mm_mean"', '"pos_error_mm_max"', '"merged"', '"missed"', '"""Count ID switches over a sequence of matched frames.\n\n    ``frames``: list of (ground_truth, tracks) where ground_truth items\n    carry {id, color, x, y} and tracks are Tracker track dicts (or\n    {id, color, x, y}). A switch is a ground-truth cube whose matched\n    track ID changes between consecutive frames where it was matched.\n    """', '"color"', '"color"', '"x"', '"x"', '"y"', '"y"', '"id"', '"id"', '"""Per-run measured summary: latency, detection quality, tracking.\n\n    Feed every frame\'s detections (+ ground truth when scoring) and the\n    tracker; ``summary()`` returns plain numbers for the run log. Misses\n    are counted with their ground-truth identity, never hidden.\n    """', '"tp"', '"fp"', '"fn"', '"merged"', '"pos_error_mm_mean"', '"pos_error_mm_mean"', '"missed"', '"t"', '"color"', '"color"', '"x"', '"x"', '"y"', '"y"', '"cause"', '"no_detection_within_gate"', '"frames"', '"precision"', '"recall"', '"tp"', '"fp"', '"fn"', '"merged_blobs"', '"pos_error_mm_mean"', '"latency_ms_mean"', '"latency_ms_p95"', '"misses_logged"', '"tracks"']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 190

PREFIX_CLASSES = ['', 'r', 'b', 'f', 'u', 'rb', 'br', 'rf', 'fr', 'ur', 'ru']
QUOTE_CLASSES = ['"', "'", '"""', "'''"]


def prefix_quote(s):
    i = 0
    while i < len(s) and s[i].isalpha():
        i += 1
    rest = s[i:]
    assert rest[:1] in ('"', chr(39)), s[:50]
    if rest.startswith('"""') or rest.startswith(chr(39) * 3):
        return s[:i].lower(), rest[:3]
    return s[:i].lower(), rest[:1]


def string_tokens():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    return [t for t in toks if t.type == tokenize.STRING]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision string-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"string-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_string_total_exact():
    assert len(string_tokens()) == EXPECTED_TOTAL


def test_vision_string_distinct_exact():
    assert len(set(t.string for t in string_tokens())) == EXPECTED_DISTINCT


def test_vision_string_singletons_exact():
    counts = Counter(t.string for t in string_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_SINGLETONS


def test_vision_string_prefixes_exact():
    counts = Counter(prefix_quote(t.string)[0] for t in string_tokens())
    assert {p: counts.get(p, 0) for p in PREFIX_CLASSES} == EXPECTED_PREFIXES
    assert set(counts) <= set(PREFIX_CLASSES)


def test_vision_string_quotes_exact():
    counts = Counter(prefix_quote(t.string)[1] for t in string_tokens())
    assert {q: counts.get(q, 0) for q in QUOTE_CLASSES} == EXPECTED_QUOTES
    assert set(counts) <= set(QUOTE_CLASSES)


def test_vision_string_top_repeated_exact():
    counts = Counter(t.string for t in string_tokens())
    top = sorted((kv for kv in counts.items() if kv[1] >= 2),
                 key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top == EXPECTED_TOP_REPEATED


def test_vision_string_positions_exact():
    assert [t.start for t in string_tokens()] == EXPECTED_POSITIONS


def test_vision_string_roots_exact():
    assert [t.string for t in string_tokens()] == EXPECTED_ROOTS


def test_vision_string_fstring_tokens_excluded():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    fstring = [t for t in toks
               if tokenize.tok_name[t.type].startswith("FSTRING")]
    # STRING count is pinned separately; f-string parts never counted there.
    assert all(t.type != tokenize.STRING for t in fstring)


def test_vision_doc_string_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(string_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
