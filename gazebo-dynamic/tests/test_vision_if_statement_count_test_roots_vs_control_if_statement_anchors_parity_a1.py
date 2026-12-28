"""Static parity contract (#2502): scripts/vision.py if-statement
count/test roots vs CONTROL.md vision if-statement anchors.

Pins the exact AST If node count, positions and test-expression root
names (Name ids in each test, in source order, flattened across ifs;
attribute roots included) in vision.py, and the documented
``vision if-statement`` anchor occurrences in CONTROL.md (exact empty
set: the doc carries no such anchor, and no ``if-statement``
occurrence at all), so the code/doc state is pinned exactly as it
stands. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_IF_COUNT = 43
EXPECTED_IF_POSITIONS = [(155, 8), (163, 8), (166, 8), (203, 4), (209, 4), (217, 4), (218, 8), (222, 4), (274, 12), (283, 12), (290, 12), (295, 12), (298, 12), (301, 12), (303, 12), (311, 12), (313, 12), (368, 12), (369, 16), (379, 8), (383, 8), (388, 8), (406, 16), (409, 16), (414, 12), (420, 12), (430, 16), (437, 12), (480, 8), (483, 8), (485, 4), (492, 4), (515, 12), (518, 12), (523, 8), (557, 16), (560, 16), (565, 12), (569, 12), (592, 8), (594, 8), (600, 12), (624, 8)]
EXPECTED_TEST_ROOTS = ['pts', 'lo', 'hi', 'frame_bgr', 'vignette', 'k', 'k', 'noise_sigma', 'cover', 'esc', 'area', 'moments', 'area', 'expected_blob_area', 'x', 'merged', 'shape', 'MIN_SIDE_M', 'shape', 'MAX_SIDE_M', 'partial', 'shape', 'MAX_ASPECT', 'shape', 'MIN_EXTENT', 'shape', 'MIN_SOLIDITY', 'partial', 'merged', 't', 'tr', 'self', 'tr', 'len', 'hist', 'den', 'speed', 'self', 'd', 'tr', 'dist', 'gate', 'ti', 'matched_tracks', 'di', 'matched_dets', 'ti', 'matched_tracks', 'was_confirmed', 'tr', 'di', 'matched_dets', 'tr', 'color', 't', 'tr', 'max_age_s', 'lo', 'px', 'hi', 'cands', 'raw', 'd', 'g', 'dist', 'max_dist_m', 'di', 'used_d', 'gi', 'used_g', 'g', 'tr', 'dist', 'max_dist_m', 'gid', 'used_g', 'tid', 'used_t', 'gid', 'last_track_for', 'last_track_for', 'gid', 'tid', 'latency_ms', 'ground_truth', 'ev', 'tracker']
EXPECTED_TEST_ROOTS_PER_IF = [['pts'], ['lo'], ['hi'], ['frame_bgr'], ['vignette'], ['k'], ['k'], ['noise_sigma'], ['cover', 'esc'], ['area'], ['moments'], ['area', 'expected_blob_area', 'x'], ['merged'], ['shape', 'MIN_SIDE_M', 'shape', 'MAX_SIDE_M'], ['partial', 'shape', 'MAX_ASPECT', 'shape', 'MIN_EXTENT', 'shape', 'MIN_SOLIDITY'], ['partial'], ['merged'], ['t', 'tr', 'self'], ['tr'], ['len', 'hist'], ['den'], ['speed', 'self'], ['d', 'tr'], ['dist', 'gate'], ['ti', 'matched_tracks', 'di', 'matched_dets'], ['ti', 'matched_tracks'], ['was_confirmed', 'tr'], ['di', 'matched_dets'], ['tr', 'color', 't', 'tr', 'max_age_s'], ['lo', 'px', 'hi'], ['cands'], ['raw'], ['d', 'g'], ['dist', 'max_dist_m'], ['di', 'used_d', 'gi', 'used_g'], ['g', 'tr'], ['dist', 'max_dist_m'], ['gid', 'used_g', 'tid', 'used_t'], ['gid', 'last_track_for', 'last_track_for', 'gid', 'tid'], ['latency_ms'], ['ground_truth'], ['ev'], ['tracker']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_IF_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 43


def if_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree) if isinstance(node, ast.If)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def if_positions():
    return [(node.lineno, node.col_offset) for node in if_nodes()]


def if_test_roots_per_if():
    per_if = []
    for node in if_nodes():
        names = sorted(
            (x for x in ast.walk(node.test) if isinstance(x, ast.Name)),
            key=lambda x: (x.lineno, x.col_offset),
        )
        per_if.append([x.id for x in names])
    return per_if


def if_test_roots():
    roots = []
    for names in if_test_roots_per_if():
        roots += names
    return roots


def doc_anchors():
    return re.findall(r"vision if-statement", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_if_statement_occurrences():
    return len(re.findall(r"if-statement", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_if_statement_count_exact():
    assert len(if_nodes()) == EXPECTED_IF_COUNT


def test_vision_if_statement_positions_exact():
    assert if_positions() == EXPECTED_IF_POSITIONS


def test_vision_if_statement_test_roots_exact():
    assert if_test_roots() == EXPECTED_TEST_ROOTS


def test_vision_if_statement_test_roots_per_if_exact():
    assert if_test_roots_per_if() == EXPECTED_TEST_ROOTS_PER_IF


def test_vision_doc_if_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_if_statement_occurrences_zero():
    assert (doc_if_statement_occurrences()
            == EXPECTED_DOC_IF_STATEMENT_OCCURRENCES)


def test_vision_if_statement_parity_gap_pinned():
    assert len(if_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
