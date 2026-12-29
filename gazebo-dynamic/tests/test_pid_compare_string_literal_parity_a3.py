"""Static parity: pid_compare.py string literals vs PID.md anchors (issue #3016)."""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pid_compare.py"
DOC = ROOT / "PID.md"
EXPECTED_ROWS = [(1, 1128), (44, 59), (67, 2), (67, 10), (68, 13), (70, 10), (71, 13), (72, 14), (74, 14), (75, 13), (77, 14), (87, 7), (88, 13), (89, 3), (91, 7), (92, 19), (93, 18), (94, 14), (95, 13), (96, 14), (97, 9), (98, 10), (98, 15), (99, 10), (99, 14), (101, 3), (102, 7), (102, 10), (103, 7), (103, 7), (108, 5), (108, 6), (109, 42), (110, 7), (110, 9), (115, 2), (115, 3), (117, 8), (123, 1), (126, 2), (126, 2), (126, 5), (126, 5), (126, 6), (127, 6), (128, 10), (128, 16), (129, 6), (130, 1), (130, 16), (132, 1), (132, 15), (133, 0), (135, 4), (135, 10), (135, 13), (135, 13), (136, 13), (136, 14), (136, 14), (137, 14), (139, 3), (140, 10), (140, 13), (140, 13), (141, 14), (141, 14), (142, 13), (142, 14), (145, 3), (149, 2), (149, 3), (150, 8), (155, 2), (155, 4), (156, 8), (156, 23), (157, 12), (158, 5), (161, 71), (164, 15), (168, 8)]
EXPECTED_STATS = (82, 60, 1, 3, 1128)  # count, unique, empty, single-char, max length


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
    assert "pid-compare string-literal" not in doc.lower()


def test_doc_domain_anchors_kept():
    doc = DOC.read_text(encoding="utf-8")
    assert 'kp=8, kd=0.55, ki=1.2' in doc
    assert 'hard cap 1.40' in doc
    assert 'integral clamp ±0.03' in doc


def test_no_target_execution_needed():
    # AST/text only: parsing must not import or execute the target script.
    assert ast.parse(SCRIPT.read_text(encoding="utf-8")) is not None
