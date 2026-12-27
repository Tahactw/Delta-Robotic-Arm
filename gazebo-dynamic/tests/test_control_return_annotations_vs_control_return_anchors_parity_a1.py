"""Static parity contract for Issue #1440 (Agent 1).

Pins control.py function return-annotation names against CONTROL.md
return anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

# Exact current state: every function is unannotated for its return.
EXPECTED_FUNCTION_RETURNS = [('_require_finite', None), ('__init__', None), ('_solve', None), ('sample', None), ('move_duration', None), ('__init__', None), ('at', None), ('gravity_inertia_feedforward', None), ('__init__', None), ('step', None), ('saturation_fraction', None), ('__init__', None), ('compensate', None), ('__init__', None), ('grid_size', None), ('drop_point', None), ('record', None), ('summary', None), ('__init__', None), ('_validate_q', None), ('reset', None), ('step', None)]
EXPECTED_RETURN_ANNOTATION_NAMES = frozenset()
# CONTROL.md contains no "->" return anchor; the word return(s) occurs
# exactly 1 time(s) and never as an annotation anchor.
EXPECTED_DOC_ARROW_ANCHORS = 0
EXPECTED_DOC_RETURN_WORD_COUNT = 1


def _function_returns():
    tree = ast.parse(SOURCE.read_text(encoding="utf-8"))
    found = [
        (node.lineno, node.name, ast.unparse(node.returns) if node.returns else None)
        for node in ast.walk(tree)
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
    ]
    return [(name, ret) for _, name, ret in sorted(found)]


def test_function_return_annotations_exact():
    assert _function_returns() == EXPECTED_FUNCTION_RETURNS


def test_return_annotation_name_set_is_empty():
    names = {ret for _, ret in _function_returns() if ret is not None}
    assert names == EXPECTED_RETURN_ANNOTATION_NAMES


def test_doc_return_anchors_exact():
    text = DOC.read_text(encoding="utf-8")
    assert text.count("->") == EXPECTED_DOC_ARROW_ANCHORS
    assert len(re.findall(r"\breturns?\b", text, re.IGNORECASE)) == EXPECTED_DOC_RETURN_WORD_COUNT
