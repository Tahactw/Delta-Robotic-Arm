"""#1595 sweep.py exception-handler types vs THROUGHPUT.md anchors (static).

AST/text only; target code is never imported or executed. Measured anchors
below are Dash's gate record, not re-measured here.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
TREE = ast.parse(SRC)
HANDLERS = sorted(
    (n.lineno, None if n.type is None else ast.unparse(n.type), n.name)
    for n in ast.walk(TREE) if isinstance(n, ast.ExceptHandler))

def test_handler_types_exact_no_bare():
    assert [h[1] for h in HANDLERS] == ["ValueError", "Exception"]
    assert all(h[1] is not None for h in HANDLERS)  # no bare handler
    assert [h[2] for h in HANDLERS] == ["exc", "exc"]
    assert sum(isinstance(n, ast.Try) for n in ast.walk(TREE)) == 2

def test_handlers_record_not_reraise():
    assert 'reasons.append(f"scenario_invalid: {exc}")' in SRC
    assert 'row["failures"] = f"{type(exc).__name__}: {exc}"[:300]' in SRC
    assert "except Exception as exc:  # keep sweeping; record honestly" in SRC

def test_doc_exception_anchor_only_valueerror():
    toks = sorted(set(re.findall(
        r"\b[A-Za-z_][A-Za-z0-9_]*(?:Error|Exception|Exit|Interrupt)\b", DOC)))
    assert toks == ["ValueError"]
    assert DOC.count("ValueError") == 1
    assert "`kinematics.ik` raises ValueError, `send_q` did not catch" in DOC

def test_handled_not_raised_divergence_pinned():
    # Doc's ValueError is a raised-and-uncaught IK error; sweep.py instead
    # catches ValueError (preflight) and broad Exception (per point).
    assert "Exception" not in DOC
    assert DOC.lower().count("except") == 0
    assert DOC.lower().count("handler") == 0
    assert DOC.count("sweep") == 10 and DOC.lower().count("sweep") == 11

def test_measured_anchors_kept_not_remeasured():
    assert DOC.count("12/12") == 2 and DOC.count("10.36") == 2
    assert DOC.count("0.79%") == 2 and DOC.count("13.0") == 1
