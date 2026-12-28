"""Static parity: sweep.py string literals vs THROUGHPUT.md anchors (issue #3018)."""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sweep.py"
DOC = ROOT / "THROUGHPUT.md"
EXPECTED_ROWS = [(2, 2220), (65, 0), (65, 1), (69, 2), (69, 6), (69, 6), (76, 17), (77, 1), (77, 19), (77, 156), (85, 474), (97, 17), (98, 19), (102, 9), (102, 16), (103, 11), (105, 5), (105, 10), (106, 8), (107, 11), (108, 13), (110, 18), (116, 4), (116, 5), (117, 10), (118, 8), (119, 11), (120, 13), (123, 4), (123, 6), (123, 18), (124, 11), (124, 15), (125, 5), (125, 13), (126, 5), (126, 6), (126, 8), (127, 0), (127, 0), (127, 0), (127, 8), (127, 8), (127, 12), (128, 0), (128, 0), (128, 10), (128, 16), (129, 0), (129, 0), (129, 16), (129, 21), (130, 0), (130, 6), (135, 28), (136, 1), (142, 7), (143, 7), (144, 1), (144, 22), (146, 20), (147, 6), (147, 7), (150, 2), (150, 2), (150, 3), (150, 20), (153, 15), (154, 6), (154, 7), (155, 6), (155, 10), (159, 7), (160, 15), (164, 7), (164, 15), (165, 2), (165, 8), (166, 12), (167, 8), (168, 10), (169, 16), (170, 21), (171, 16), (173, 2), (173, 8), (174, 6), (182, 6), (182, 10), (182, 13), (183, 5), (183, 8), (193, 2), (193, 6), (195, 12), (196, 15), (197, 11), (198, 20), (204, 10), (204, 10), (205, 8), (205, 10), (206, 7), (206, 10), (207, 128), (211, 7), (211, 10), (212, 65), (214, 5), (215, 8), (216, 6), (217, 7), (218, 9), (219, 5), (222, 43), (225, 7), (226, 9), (226, 19), (230, 8)]
EXPECTED_STATS = (119, 76, 9, 4, 2220)  # count, unique, empty, single-char, max length


def _values():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)]


def test_string_literal_rows_exact():
    assert sorted((n.lineno, len(n.value)) for n in _values()) == EXPECTED_ROWS


def test_string_literal_value_roots_exact():
    vals = [n.value for n in _values()]
    assert (len(vals), len(set(vals)), sum(v == "" for v in vals),
            sum(len(v) == 1 for v in vals), max(map(len, vals))) == EXPECTED_STATS


def test_doc_string_literal_anchors_empty():
    doc = DOC.read_text(encoding="utf-8")
    assert re.findall(r"string[- ]literal", doc, re.I) == []
    assert "sweep string-literal" not in doc.lower()


def test_doc_domain_anchors_kept():
    doc = DOC.read_text(encoding="utf-8")
    assert '12/12' in doc
    assert 'cycle 10.36' in doc
    assert 'saturation 0.79%' in doc
    assert '13.0' in doc


def test_no_target_execution_needed():
    # AST/text only: parsing must not import or execute the target script.
    assert ast.parse(SCRIPT.read_text(encoding="utf-8")) is not None
