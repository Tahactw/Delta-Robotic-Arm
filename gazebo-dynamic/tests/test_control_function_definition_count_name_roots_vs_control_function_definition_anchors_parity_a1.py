"""Static parity contract (#2590): scripts/control.py function-definition
count/name roots vs CONTROL.md control function-definition anchors.

Pins the exact AST FunctionDef/AsyncFunctionDef node count, positions,
kinds, function names and name roots (first underscore-separated token
of each function name, in source order) in control.py, and the
documented ``control function-definition`` anchor occurrences in
CONTROL.md (exact empty set: the doc carries no such anchor, and no
``function-definition`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_FUNCTION_COUNT = 22
EXPECTED_FUNCTION_POSITIONS = [(44, 0), (71, 4), (93, 4), (120, 4), (139, 0), (160, 4), (170, 4), (198, 0), (235, 4), (246, 4), (266, 4), (283, 4), (289, 4), (315, 4), (338, 4), (341, 4), (358, 4), (362, 4), (405, 4), (425, 4), (437, 4), (444, 4)]
EXPECTED_FUNCTION_KINDS = ['FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef']
EXPECTED_FUNCTION_NAMES = ['_require_finite', '__init__', '_solve', 'sample', 'move_duration', '__init__', 'at', 'gravity_inertia_feedforward', '__init__', 'step', 'saturation_fraction', '__init__', 'compensate', '__init__', 'grid_size', 'drop_point', 'record', 'summary', '__init__', '_validate_q', 'reset', 'step']
EXPECTED_FUNCTION_NAME_ROOTS = ['', '', '', 'sample', 'move', '', 'at', 'gravity', '', 'step', 'saturation', '', 'compensate', '', 'grid', 'drop', 'record', 'summary', '', '', 'reset', 'step']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FUNCTION_DEFINITION_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 22


def function_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))),
        key=lambda node: (node.lineno, node.col_offset),
    )


def function_positions():
    return [(node.lineno, node.col_offset) for node in function_nodes()]


def function_kinds():
    return [type(node).__name__ for node in function_nodes()]


def function_names():
    return [node.name for node in function_nodes()]


def function_name_roots():
    return [node.name.split("_")[0] for node in function_nodes()]


def doc_anchors():
    return re.findall(r"control function-definition", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_function_definition_occurrences():
    return len(re.findall(r"function-definition", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_function_definition_count_exact():
    assert len(function_nodes()) == EXPECTED_FUNCTION_COUNT


def test_control_function_definition_positions_exact():
    assert function_positions() == EXPECTED_FUNCTION_POSITIONS


def test_control_function_definition_kinds_exact():
    assert function_kinds() == EXPECTED_FUNCTION_KINDS


def test_control_function_definition_names_exact():
    assert function_names() == EXPECTED_FUNCTION_NAMES


def test_control_function_definition_name_roots_exact():
    assert function_name_roots() == EXPECTED_FUNCTION_NAME_ROOTS


def test_control_doc_function_definition_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_function_definition_occurrences_zero():
    assert (doc_function_definition_occurrences()
            == EXPECTED_DOC_FUNCTION_DEFINITION_OCCURRENCES)


def test_control_function_definition_parity_gap_pinned():
    assert len(function_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
