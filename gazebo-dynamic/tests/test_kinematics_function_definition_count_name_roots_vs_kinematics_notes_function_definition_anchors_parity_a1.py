"""Static parity contract (#2591): scripts/kinematics.py function-definition
count/name roots vs KINEMATICS_NOTES.md kinematics function-definition anchors.

Pins the exact AST FunctionDef/AsyncFunctionDef node count, positions,
kinds, function names and name roots (first underscore-separated token
of each function name, in source order) in kinematics.py, and the
documented ``kinematics function-definition`` anchor occurrences in
KINEMATICS_NOTES.md (exact empty set: the doc carries no such anchor, and no
``function-definition`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_FUNCTION_COUNT = 1
EXPECTED_FUNCTION_POSITIONS = [(5, 0)]
EXPECTED_FUNCTION_KINDS = ['FunctionDef']
EXPECTED_FUNCTION_NAMES = ['ik']
EXPECTED_FUNCTION_NAME_ROOTS = ['ik']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FUNCTION_DEFINITION_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1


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
    return re.findall(r"kinematics function-definition", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_function_definition_occurrences():
    return len(re.findall(r"function-definition", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_function_definition_count_exact():
    assert len(function_nodes()) == EXPECTED_FUNCTION_COUNT


def test_kinematics_function_definition_positions_exact():
    assert function_positions() == EXPECTED_FUNCTION_POSITIONS


def test_kinematics_function_definition_kinds_exact():
    assert function_kinds() == EXPECTED_FUNCTION_KINDS


def test_kinematics_function_definition_names_exact():
    assert function_names() == EXPECTED_FUNCTION_NAMES


def test_kinematics_function_definition_name_roots_exact():
    assert function_name_roots() == EXPECTED_FUNCTION_NAME_ROOTS


def test_kinematics_doc_function_definition_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_function_definition_occurrences_zero():
    assert (doc_function_definition_occurrences()
            == EXPECTED_DOC_FUNCTION_DEFINITION_OCCURRENCES)


def test_kinematics_function_definition_parity_gap_pinned():
    assert len(function_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
