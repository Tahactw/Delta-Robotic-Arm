"""Static parity contract (#2651): scripts/kinematics.py name-reference
count/root names vs KINEMATICS_NOTES.md kinematics name-reference anchors.

Pins the exact AST Name node count, positions, name ids,
contexts and root names (each Name node's own id, in source order) in
kinematics.py, and the documented ``kinematics name-reference`` anchor
occurrences in KINEMATICS_NOTES.md (exact empty set: the doc carries no such anchor,
and no ``name-reference`` occurrence at all), so the code/doc state
is pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_NAME_REFERENCE_COUNT = 166
EXPECTED_NAME_REFERENCE_POSITIONS = [(2, 0), (2, 4), (2, 8), (2, 12), (3, 0), (4, 0), (4, 7), (11, 4), (11, 8), (11, 19), (11, 22), (12, 7), (12, 30), (12, 37), (12, 49), (13, 14), (13, 42), (14, 4), (14, 11), (15, 8), (15, 15), (16, 8), (16, 12), (16, 22), (16, 29), (16, 35), (16, 42), (17, 8), (17, 12), (17, 15), (17, 19), (17, 33), (18, 8), (18, 12), (18, 16), (18, 19), (19, 8), (19, 12), (19, 16), (22, 8), (22, 12), (22, 17), (22, 19), (22, 22), (23, 8), (23, 12), (23, 23), (23, 30), (23, 36), (23, 43), (24, 8), (24, 13), (24, 15), (27, 11), (27, 15), (27, 21), (27, 31), (27, 57), (28, 8), (28, 14), (28, 22), (28, 26), (28, 34), (29, 8), (29, 13), (29, 21), (29, 29), (29, 37), (29, 50), (30, 8), (30, 13), (30, 21), (31, 11), (31, 29), (31, 55), (32, 8), (32, 13), (32, 18), (33, 11), (33, 30), (33, 56), (34, 8), (34, 13), (34, 17), (35, 8), (35, 12), (35, 20), (37, 8), (37, 15), (37, 17), (37, 27), (37, 30), (37, 35), (38, 8), (38, 15), (38, 17), (38, 28), (38, 31), (38, 36), (39, 8), (39, 15), (39, 20), (39, 26), (39, 31), (40, 8), (40, 12), (40, 16), (40, 37), (41, 8), (41, 11), (41, 18), (41, 21), (41, 24), (42, 8), (42, 18), (42, 29), (42, 31), (43, 8), (43, 22), (43, 26), (43, 30), (43, 32), (43, 36), (43, 38), (44, 4), (44, 9), (44, 18), (45, 11), (45, 18), (45, 30), (45, 42), (45, 68), (46, 11), (46, 15), (47, 3), (48, 8), (49, 8), (49, 10), (49, 12), (49, 15), (49, 19), (49, 25), (49, 28), (49, 39), (50, 12), (50, 14), (50, 21), (50, 31), (51, 12), (51, 14), (51, 24), (51, 31), (51, 36), (51, 43), (51, 53), (51, 55), (51, 64), (51, 67), (51, 70), (52, 12), (52, 18), (52, 21), (52, 27), (52, 42), (52, 44), (52, 47)]
EXPECTED_NAME_REFERENCE_NAMES = ['Rb', 'Rp', 'L1', 'L2', 'ZB', 'PHIS', 'np', 'p', 'np', 'p', 'float', 'p', 'np', 'np', 'p', 'ValueError', 'p', 'qs', 'elbows', 'phi', 'PHIS', 'u', 'np', 'np', 'phi', 'np', 'phi', 'S', 'Rb', 'u', 'np', 'ZB', 'A', 'p', 'Rp', 'u', 'd', 'A', 'S', 'du', 'dz', 'd', 'u', 'd', 't', 'np', 'np', 'phi', 'np', 'phi', 'dt', 'd', 't', 'abs', 'dt', 'L2', 'ValueError', 'p', 'L2e', 'np', 'max', 'L2', 'dt', 'c', 'L1', 'du', 'dz', 'L2e', 'L1', 'r2', 'du', 'dz', 'r2', 'ValueError', 'p', 'h2', 'r2', 'c', 'h2', 'ValueError', 'p', 'h2', 'max', 'h2', 'h', 'np', 'h2', 'base', 'c', 'np', 'du', 'dz', 'r2', 'perp', 'h', 'np', 'dz', 'du', 'r2', 'cands', 'base', 'perp', 'base', 'perp', 'e', 'max', 'cands', 'v', 'a', 'negb', 'e', 'b', 'negb', 'qs', 'np', 'b', 'a', 'elbows', 'S', 'L1', 'a', 'u', 'b', 'np', 'qs', 'np', 'qs', 'np', 'np', 'qs', 'ValueError', 'p', 'qs', 'elbows', '__name__', 'p', 'q', 'e', 'ik', 'p', 'print', 'p', 'np', 'q', 'i', 'phi', 'enumerate', 'PHIS', 'u', 'np', 'np', 'phi', 'np', 'phi', 'A', 'np', 'p', 'Rp', 'u', 'print', 'i', 'round', 'np', 'e', 'i', 'A']
EXPECTED_NAME_REFERENCE_CONTEXTS = ['Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Store', 'Store', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Store', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Store', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load']
EXPECTED_NAME_REFERENCE_ROOT_NAMES = ['Rb', 'Rp', 'L1', 'L2', 'ZB', 'PHIS', 'np', 'p', 'np', 'p', 'float', 'p', 'np', 'np', 'p', 'ValueError', 'p', 'qs', 'elbows', 'phi', 'PHIS', 'u', 'np', 'np', 'phi', 'np', 'phi', 'S', 'Rb', 'u', 'np', 'ZB', 'A', 'p', 'Rp', 'u', 'd', 'A', 'S', 'du', 'dz', 'd', 'u', 'd', 't', 'np', 'np', 'phi', 'np', 'phi', 'dt', 'd', 't', 'abs', 'dt', 'L2', 'ValueError', 'p', 'L2e', 'np', 'max', 'L2', 'dt', 'c', 'L1', 'du', 'dz', 'L2e', 'L1', 'r2', 'du', 'dz', 'r2', 'ValueError', 'p', 'h2', 'r2', 'c', 'h2', 'ValueError', 'p', 'h2', 'max', 'h2', 'h', 'np', 'h2', 'base', 'c', 'np', 'du', 'dz', 'r2', 'perp', 'h', 'np', 'dz', 'du', 'r2', 'cands', 'base', 'perp', 'base', 'perp', 'e', 'max', 'cands', 'v', 'a', 'negb', 'e', 'b', 'negb', 'qs', 'np', 'b', 'a', 'elbows', 'S', 'L1', 'a', 'u', 'b', 'np', 'qs', 'np', 'qs', 'np', 'np', 'qs', 'ValueError', 'p', 'qs', 'elbows', '__name__', 'p', 'q', 'e', 'ik', 'p', 'print', 'p', 'np', 'q', 'i', 'phi', 'enumerate', 'PHIS', 'u', 'np', 'np', 'phi', 'np', 'phi', 'A', 'np', 'p', 'Rp', 'u', 'print', 'i', 'round', 'np', 'e', 'i', 'A']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_NAME_REFERENCE_ACCESS_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 166


def name_reference_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Name)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def root_name(node):
    return node.id


def name_reference_positions():
    return [(node.lineno, node.col_offset) for node in name_reference_nodes()]


def name_reference_names():
    return [node.id for node in name_reference_nodes()]


def name_reference_contexts():
    return [type(node.ctx).__name__ for node in name_reference_nodes()]


def name_reference_root_names():
    return [root_name(node) for node in name_reference_nodes()]


def doc_anchors():
    return re.findall(r"kinematics name-reference", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_name_reference_occurrences():
    return len(re.findall(r"name-reference", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_name_reference_count_exact():
    assert len(name_reference_nodes()) == EXPECTED_NAME_REFERENCE_COUNT


def test_kinematics_name_reference_positions_exact():
    assert name_reference_positions() == EXPECTED_NAME_REFERENCE_POSITIONS


def test_kinematics_name_reference_names_exact():
    assert name_reference_names() == EXPECTED_NAME_REFERENCE_NAMES


def test_kinematics_name_reference_contexts_exact():
    assert name_reference_contexts() == EXPECTED_NAME_REFERENCE_CONTEXTS


def test_kinematics_name_reference_root_names_exact():
    assert name_reference_root_names() == EXPECTED_NAME_REFERENCE_ROOT_NAMES


def test_kinematics_doc_name_reference_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_name_reference_occurrences_zero():
    assert (doc_name_reference_occurrences()
            == EXPECTED_DOC_NAME_REFERENCE_ACCESS_OCCURRENCES)


def test_kinematics_name_reference_parity_gap_pinned():
    assert len(name_reference_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
