"""#1596 seed_gate.py exception-handler types vs RUNBOOK.md anchors (static).

AST/text only; target code is never imported or executed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
TREE = ast.parse(SRC)
HANDLERS = sorted(
    (n.lineno, None if n.type is None else ast.unparse(n.type), n.name)
    for n in ast.walk(TREE) if isinstance(n, ast.ExceptHandler))

def test_handler_types_exact_no_bare():
    assert [h[1] for h in HANDLERS] == [
        "(OSError, UnicodeDecodeError, json.JSONDecodeError)",
        "(TypeError, ValueError)",
        "(OSError, UnicodeDecodeError, csv.Error)",
        "DataError", "ValueError", "DataError"]
    assert all(h[1] is not None for h in HANDLERS)  # no bare handler
    assert [h[2] for h in HANDLERS] == ["exc", None, "exc", "exc", None, "exc"]
    assert sum(isinstance(n, ast.Try) for n in ast.walk(TREE)) == 6

def test_dotted_and_tuple_names_exact():
    types = [h[1] for h in HANDLERS]
    assert "json.JSONDecodeError" in types[0] and "csv.Error" in types[2]
    assert types.count("DataError") == 2
    assert "class DataError(Exception):" in SRC

def test_handlers_wrap_into_dataerror():
    assert SRC.count("from exc") == 2
    assert 'raise DataError(f"{path}: unreadable/malformed JSON ({exc})") from exc' in SRC
    assert 'raise DataError(f"{path}: unreadable CSV ({exc})") from exc' in SRC
    assert 'return "data-error", [str(exc)]' in SRC
    assert 'print(f"error: {exc}", file=sys.stderr)' in SRC

def test_doc_exception_anchor_only_modulenotfound():
    toks = sorted(set(re.findall(
        r"\b[A-Za-z_][A-Za-z0-9_]*(?:Error|Exception|Exit|Interrupt)\b", DOC)))
    assert toks == ["ModuleNotFoundError"]
    assert DOC.count("ModuleNotFoundError") == 1
    assert "seed_gate" not in DOC  # script unnamed in RUNBOOK

def test_code_only_divergence_and_value_anchors():
    for name in ["DataError", "OSError", "UnicodeDecodeError", "JSONDecodeError",
                 "csv.Error", "TypeError", "ValueError"]:
        assert name not in DOC
    assert DOC.count("1.40") == 2 and DOC.count("6/6") == 3
