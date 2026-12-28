"""Static parity contract (#2442): scripts/vision.py import-statement
count/module roots vs CONTROL.md vision import-statement anchors.

Pins the exact AST Import/ImportFrom node count, positions, kinds and
imported module root names in vision.py, and the documented
``vision import-statement`` anchor occurrences in CONTROL.md (exact empty
set: the doc carries no such anchor, and no ``import-statement``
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

EXPECTED_IMPORT_COUNT = 4
EXPECTED_IMPORT_POSITIONS = [(45, 0), (46, 0), (48, 0), (49, 0)]
EXPECTED_IMPORT_KINDS = ['Import', 'Import', 'Import', 'Import']
EXPECTED_MODULE_ROOTS = ['math', 'time', 'cv2', 'numpy']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_IMPORT_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 4


def import_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, (ast.Import, ast.ImportFrom))),
        key=lambda node: (node.lineno, node.col_offset),
    )


def import_positions():
    return [(node.lineno, node.col_offset) for node in import_nodes()]


def import_kinds():
    return [type(node).__name__ for node in import_nodes()]


def module_roots():
    roots = []
    for node in import_nodes():
        if isinstance(node, ast.Import):
            roots += [alias.name.split(".")[0] for alias in node.names]
        else:
            roots.append((node.module or "").split(".")[0])
    return roots


def doc_anchors():
    return re.findall(r"vision import-statement", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_import_statement_occurrences():
    return len(re.findall(r"import-statement", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_import_statement_count_exact():
    assert len(import_nodes()) == EXPECTED_IMPORT_COUNT


def test_vision_import_statement_positions_exact():
    assert import_positions() == EXPECTED_IMPORT_POSITIONS


def test_vision_import_statement_kinds_exact():
    assert import_kinds() == EXPECTED_IMPORT_KINDS


def test_vision_import_module_roots_exact():
    assert module_roots() == EXPECTED_MODULE_ROOTS


def test_vision_doc_import_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_import_statement_occurrences_zero():
    assert (doc_import_statement_occurrences()
            == EXPECTED_DOC_IMPORT_STATEMENT_OCCURRENCES)


def test_vision_import_statement_parity_gap_pinned():
    assert len(import_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
