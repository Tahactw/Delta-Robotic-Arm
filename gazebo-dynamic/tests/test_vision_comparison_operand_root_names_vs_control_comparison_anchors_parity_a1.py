"""Static parity contract (#1960): scripts/vision.py comparison-operator operand root names vs CONTROL.md vision comparison anchors.

Pins the exact ordered root names of the operand expressions of
Compare nodes (the left operand followed by each comparator, in
written order) in vision.py, in Compare source order -- a plain name
pins itself, an attribute/subscript pins its leftmost root name, and
a call pins its function root name (``<expr>`` for any other
expression shape, e.g. a literal, binary, or unary expression) --
the exact ordered unique names, exactly which of those names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "comparison"
occurrences in CONTROL.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['lo', '<expr>', 'hi', '<expr>', 'frame_bgr', '<expr>', 'k', '<expr>', '<expr>', '<expr>', 'short_side', '<expr>', '<expr>', '<expr>', 'hull_area', '<expr>', 'mask', '<expr>', 'cover', '<expr>', 'esc', '<expr>', 'area', '<expr>', 'bx', '<expr>', 'by', '<expr>', '<expr>', 'frame_w', '<expr>', 'frame_h', 'moments', '<expr>', 'area', '<expr>', 'area', '<expr>', 'shape', 'MIN_SIDE_M', 'shape', 'MAX_SIDE_M', 'shape', 'MAX_ASPECT', 'shape', 'MIN_EXTENT', 'shape', 'MIN_SOLIDITY', '<expr>', 'self', 'tr', '<expr>', 'len', '<expr>', 'den', '<expr>', 'speed', 'self', 'd', 'tr', 'dist', 'gate', 'ti', 'matched_tracks', 'di', 'matched_dets', 'ti', 'matched_tracks', '<expr>', 'self', 'tr', '<expr>', 'tr', '<expr>', 'di', 'matched_dets', 'tr', '<expr>', 'tr', 'color', '<expr>', 'max_age_s', 'lo', 'px', 'hi', 'tr', '<expr>', '<expr>', 'tr', '<expr>', 'd', 'color', 'lo', 'd', 'hi', 'd', 'g', 'dist', 'max_dist_m', 'di', 'used_d', 'gi', 'used_g', 'gi', 'used_g', 'g', 'tr', 'dist', 'max_dist_m', 'gid', 'used_g', 'tid', 'used_t', 'gid', 'last_track_for', 'last_track_for', 'tid', 'latency_ms', '<expr>', 'ground_truth', '<expr>', 'ev', '<expr>', 'tracker', '<expr>']
EXPECTED_UNIQUE_ROOT_NAMES = ['lo', '<expr>', 'hi', 'frame_bgr', 'k', 'short_side', 'hull_area', 'mask', 'cover', 'esc', 'area', 'bx', 'by', 'frame_w', 'frame_h', 'moments', 'shape', 'MIN_SIDE_M', 'MAX_SIDE_M', 'MAX_ASPECT', 'MIN_EXTENT', 'MIN_SOLIDITY', 'self', 'tr', 'len', 'den', 'speed', 'd', 'dist', 'gate', 'ti', 'matched_tracks', 'di', 'matched_dets', 'color', 'max_age_s', 'px', 'g', 'max_dist_m', 'used_d', 'gi', 'used_g', 'gid', 'tid', 'used_t', 'last_track_for', 'latency_ms', 'ground_truth', 'ev', 'tracker']
EXPECTED_ROOT_NAME_COUNT = 125
EXPECTED_DOC_ANCHORED = ['by', 'gate']
EXPECTED_NOT_DOC_ANCHORED = ['lo', '<expr>', 'hi', 'frame_bgr', 'k', 'short_side', 'hull_area', 'mask', 'cover', 'esc', 'area', 'bx', 'frame_w', 'frame_h', 'moments', 'shape', 'MIN_SIDE_M', 'MAX_SIDE_M', 'MAX_ASPECT', 'MIN_EXTENT', 'MIN_SOLIDITY', 'self', 'tr', 'len', 'den', 'speed', 'd', 'dist', 'ti', 'matched_tracks', 'di', 'matched_dets', 'color', 'max_age_s', 'px', 'g', 'max_dist_m', 'used_d', 'gi', 'used_g', 'gid', 'tid', 'used_t', 'last_track_for', 'latency_ms', 'ground_truth', 'ev', 'tracker']
EXPECTED_DOC_COMPARISON_WORD_COUNT = 0


def root_name(expr):
    while True:
        if isinstance(expr, ast.Name):
            return expr.id
        if isinstance(expr, (ast.Attribute, ast.Subscript)):
            expr = expr.value
        elif isinstance(expr, ast.Call):
            expr = expr.func
        else:
            return "<expr>"


def root_names():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare):
            operands = [node.left] + node.comparators
            for index, value in enumerate(operands):
                found.append(
                    ((node.lineno, node.col_offset, index), root_name(value))
                )
    return [value for _pos, value in sorted(found)]


def unique_root_names():
    names = []
    for name in root_names():
        if name not in names:
            names.append(name)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if name != "<expr>"
        and re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_vision_comparison_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_vision_comparison_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_vision_comparison_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_vision_comparison_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_vision_comparison_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_comparison_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"comparison", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMPARISON_WORD_COUNT
