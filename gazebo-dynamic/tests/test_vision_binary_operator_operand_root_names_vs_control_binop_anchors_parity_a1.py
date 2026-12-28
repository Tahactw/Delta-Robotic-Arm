"""Static parity contract (#1990): scripts/vision.py binary-operator operand root names vs CONTROL.md vision binop anchors.

Pins the exact ordered root names of the operand expressions of
BinOp nodes (the left operand followed by the right operand, in
written order) in vision.py, in BinOp source order -- a plain name
pins itself, an attribute/subscript pins its leftmost root name, and
a call pins its function root name (``<expr>`` for any other
expression shape, e.g. a literal, binary, or unary expression) --
the exact ordered unique names, exactly which of those names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "binop"
occurrences in CONTROL.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['<expr>', 'math', 'W', '<expr>', 'HFOV', '<expr>', '<expr>', 'FX', 'CAM_POS', 'CUBE_TOP_Z', 'CUBE_SIZE_M', 'M_PER_PX', 'x', 'CAM_POS', '<expr>', 'FX', '<expr>', 'dx', '<expr>', '<expr>', '<expr>', '<expr>', 'CAM_POS', 'CUBE_TOP_Z', '<expr>', '<expr>', '<expr>', 'CAM_POS', 'CUBE_SIZE_M', 'CUBE_TOP_Z', 'side_px', '<expr>', 'side_px', 'side_face_px', '<expr>', 'FX', 'u', '<expr>', 'W', '<expr>', '<expr>', 'FY', 'v', '<expr>', 'H', '<expr>', 'd', 'np', '<expr>', 'd', 'z', 'CAM_POS', 'CAM_POS', '<expr>', 't', 'd', 'CAM_POS', 'z', '<expr>', 't', 'x', 'CAM_POS', '<expr>', 't', 'y', 'CAM_POS', '<expr>', 'W', '<expr>', '<expr>', 'xn', 'FX', '<expr>', 'H', '<expr>', '<expr>', 'yn', 'FY', 'np', '<expr>', '<expr>', '<expr>', '<expr>', 'math', '<expr>', '<expr>', '<expr>', 'mean', '<expr>', '<expr>', '<expr>', 'math', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'np', '<expr>', 'centre', 'spread', 'hue_margin', 'int', 'sat_margin', 'int', 'val_margin', 'centre', 'half', 'centre', 'half', 'int', '<expr>', 'int', '<expr>', 'hsv', '<expr>', 'hsv', '<expr>', 'frame_bgr', '<expr>', 'np', 'float', 'img', 'float', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'xx', '<expr>', 'w', '<expr>', 'w', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'yy', '<expr>', 'h', '<expr>', 'h', '<expr>', '<expr>', '<expr>', 'float', 'np', 'r2', '<expr>', 'img', '<expr>', 'k', '<expr>', 'out', 'noise', 'long_side', 'short_side', 'area', '<expr>', 'rw', 'rh', 'rw', 'rh', 'area', 'hull_area', 'math', 'M_PER_PX', 'lo', 'esc', 'lo', 'esc', 'cv2', 'float', 'frame_h', 'frame_w', 'bx', 'bw', 'by', 'bh', 'moments', 'moments', 'moments', 'moments', '<expr>', 'expected_blob_area', 'MERGED_AREA_FACTOR', 'expected_blob_area', 'max', 'max', '<expr>', 'abs', 'shape', '<expr>', '<expr>', '<expr>', '<expr>', 'MAX_ASPECT', 'shape', '<expr>', '<expr>', '<expr>', 'time', 't0', 't', 'track', 'self', '<expr>', '<expr>', 'self', '<expr>', 'unseen', 't', 'tr', 'sum', 'len', '<expr>', '<expr>', 'h', 'mt', 'sum', 'den', '<expr>', 'h', 'h', 'mt', 'sum', 'den', '<expr>', 'h', 'h', 'mt', 'self', 'speed', 'self', 'speed', 'len', 'len', 'px', 'd', 'py', 'd', 't', 'h', 'tr', '<expr>', 'tr', '<expr>', 't', 'tr', 'tr', '<expr>', 'tr', 'dt', 'tr', '<expr>', 'tr', 'dt', 't', 'tr', 'd', 'g', 'd', 'g', 'dist', '<expr>', 'len', 'tp', 'len', 'tp', 'tp', '<expr>', 'tp', 'fp', 'tp', 'fp', 'tp', '<expr>', 'tp', 'fn', 'tp', 'fn', 'sum', 'len', 'len', 'len', 'g', 'tr', 'g', 'tr', 'self', '<expr>', 'self', 'self', 'self', 'self', 'self', '<expr>', 'self', 'self', 'self', 'self', 'sum', 'len', 'sum', 'len', 'len', '<expr>', '<expr>', 'len']
EXPECTED_UNIQUE_ROOT_NAMES = ['<expr>', 'math', 'W', 'HFOV', 'FX', 'CAM_POS', 'CUBE_TOP_Z', 'CUBE_SIZE_M', 'M_PER_PX', 'x', 'dx', 'side_px', 'side_face_px', 'u', 'FY', 'v', 'H', 'd', 'np', 'z', 't', 'y', 'xn', 'yn', 'mean', 'centre', 'spread', 'hue_margin', 'int', 'sat_margin', 'val_margin', 'half', 'hsv', 'frame_bgr', 'float', 'img', 'xx', 'w', 'yy', 'h', 'r2', 'k', 'out', 'noise', 'long_side', 'short_side', 'area', 'rw', 'rh', 'hull_area', 'lo', 'esc', 'cv2', 'frame_h', 'frame_w', 'bx', 'bw', 'by', 'bh', 'moments', 'expected_blob_area', 'MERGED_AREA_FACTOR', 'max', 'abs', 'shape', 'MAX_ASPECT', 'time', 't0', 'track', 'self', 'unseen', 'tr', 'sum', 'len', 'mt', 'den', 'speed', 'px', 'py', 'dt', 'g', 'dist', 'tp', 'fp', 'fn']
EXPECTED_ROOT_NAME_COUNT = 312
EXPECTED_DOC_ANCHORED = ['v', 'z', 'mean', 'spread', 'half', 'by', 'max', 'time', 'py']
EXPECTED_NOT_DOC_ANCHORED = ['<expr>', 'math', 'W', 'HFOV', 'FX', 'CAM_POS', 'CUBE_TOP_Z', 'CUBE_SIZE_M', 'M_PER_PX', 'x', 'dx', 'side_px', 'side_face_px', 'u', 'FY', 'H', 'd', 'np', 't', 'y', 'xn', 'yn', 'centre', 'hue_margin', 'int', 'sat_margin', 'val_margin', 'hsv', 'frame_bgr', 'float', 'img', 'xx', 'w', 'yy', 'h', 'r2', 'k', 'out', 'noise', 'long_side', 'short_side', 'area', 'rw', 'rh', 'hull_area', 'lo', 'esc', 'cv2', 'frame_h', 'frame_w', 'bx', 'bw', 'bh', 'moments', 'expected_blob_area', 'MERGED_AREA_FACTOR', 'abs', 'shape', 'MAX_ASPECT', 't0', 'track', 'self', 'unseen', 'tr', 'sum', 'len', 'mt', 'den', 'speed', 'px', 'dt', 'g', 'dist', 'tp', 'fp', 'fn']
EXPECTED_DOC_BINOP_WORD_COUNT = 0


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
        if isinstance(node, ast.BinOp):
            operands = [node.left, node.right]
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


def test_vision_binary_operator_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_vision_binary_operator_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_vision_binary_operator_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_vision_binary_operator_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_vision_binary_operator_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_binop_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"binop", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BINOP_WORD_COUNT
