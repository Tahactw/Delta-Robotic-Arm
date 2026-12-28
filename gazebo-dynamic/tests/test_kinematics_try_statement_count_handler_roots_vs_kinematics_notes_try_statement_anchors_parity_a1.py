"""Static parity contract (#2561): scripts/kinematics.py try-statement
count/handler roots vs KINEMATICS_NOTES.md kinematics try-statement anchors.

Pins the exact AST Try/TryStar node count, positions, kinds,
except-handler count and handler type root names (Name ids in each
handler type, in source order, flattened across try statements;
``<bare>`` for a bare except) in kinematics.py, and the documented
``kinematics try-statement`` anchor occurrences in KINEMATICS_NOTES.md (exact empty
set: the doc carries no such anchor, and no ``try-statement``
occurrence at all), so the code/doc state is pinned exactly as it
stands. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TRY_COUNT = 0
EXPECTED_TRY_POSITIONS = []
EXPECTED_TRY_KINDS = []
EXPECTED_HANDLER_COUNT = 0
EXPECTED_HANDLER_ROOTS = []
EXPECTED_HANDLER_ROOTS_PER_TRY = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_TRY_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0

TRY_TYPES = (ast.Try,) + ((ast.TryStar,) if hasattr(ast, "TryStar")
                          else ())


def try_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, TRY_TYPES)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def try_positions():
    return [(node.lineno, node.col_offset) for node in try_nodes()]


def try_kinds():
    return [type(node).__name__ for node in try_nodes()]


def handler_count():
    return sum(len(node.handlers) for node in try_nodes())


def handler_roots_per_try():
    per_try = []
    for node in try_nodes():
        roots = []
        for handler in node.handlers:
            if handler.type is None:
                roots.append("<bare>")
            else:
                names = sorted(
                    (x for x in ast.walk(handler.type)
                     if isinstance(x, ast.Name)),
                    key=lambda x: (x.lineno, x.col_offset),
                )
                roots += [x.id for x in names]
        per_try.append(roots)
    return per_try


def handler_roots():
    roots = []
    for names in handler_roots_per_try():
        roots += names
    return roots


def doc_anchors():
    return re.findall(r"kinematics try-statement", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_try_statement_occurrences():
    return len(re.findall(r"try-statement", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_try_statement_count_exact():
    assert len(try_nodes()) == EXPECTED_TRY_COUNT


def test_kinematics_try_statement_positions_exact():
    assert try_positions() == EXPECTED_TRY_POSITIONS


def test_kinematics_try_statement_kinds_exact():
    assert try_kinds() == EXPECTED_TRY_KINDS


def test_kinematics_try_statement_handler_count_exact():
    assert handler_count() == EXPECTED_HANDLER_COUNT


def test_kinematics_try_statement_handler_roots_exact():
    assert handler_roots() == EXPECTED_HANDLER_ROOTS


def test_kinematics_try_statement_handler_roots_per_try_exact():
    assert handler_roots_per_try() == EXPECTED_HANDLER_ROOTS_PER_TRY


def test_kinematics_doc_try_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_try_statement_occurrences_zero():
    assert (doc_try_statement_occurrences()
            == EXPECTED_DOC_TRY_STATEMENT_OCCURRENCES)


def test_kinematics_try_statement_parity_gap_pinned():
    assert len(try_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
