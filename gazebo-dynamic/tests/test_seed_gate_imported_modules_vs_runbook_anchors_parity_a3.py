"""#1407 seed_gate.py imported top-level modules vs RUNBOOK.md anchors (static).

AST/text only; target code is never imported or executed. Divergence is
pinned exactly: RUNBOOK.md never names seed_gate, and its only import
anchors are environment imports (cv2/numpy/gz/json), not this script's.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
TREE = ast.parse(SRC)
TOP = [n for n in TREE.body if isinstance(n, (ast.Import, ast.ImportFrom))]

def test_exact_top_level_imports_in_order():
    got = [(type(n).__name__, getattr(n, "module", None),
            [(a.name, a.asname) for a in n.names]) for n in TOP]
    assert got == [
        ("ImportFrom", "__future__", [("annotations", None)]),
        ("Import", None, [("argparse", None)]),
        ("Import", None, [("csv", None)]),
        ("Import", None, [("json", None)]),
        ("Import", None, [("math", None)]),
        ("Import", None, [("re", None)]),
        ("Import", None, [("sys", None)]),
        ("Import", None, [("tempfile", None)]),
        ("ImportFrom", "dataclasses",
         [("asdict", None), ("dataclass", None), ("field", None)]),
        ("ImportFrom", "pathlib", [("Path", None)]),
        ("ImportFrom", "typing",
         [("Iterable", None), ("Optional", None), ("Sequence", None)]),
    ]
    assert all(getattr(n, "level", 0) == 0 for n in TOP)  # no relative imports

def test_no_nested_imports_and_no_local_modules():
    nested = [n for n in ast.walk(TREE)
              if isinstance(n, (ast.Import, ast.ImportFrom)) and n not in TOP]
    assert nested == []
    modules = {(getattr(n, "module", None) or a.name).split(".")[0]
               for n in TOP for a in n.names}
    assert modules == {"__future__", "argparse", "csv", "json", "math",
                       "re", "sys", "tempfile", "dataclasses", "pathlib",
                       "typing"}
    assert "sys.path" not in SRC  # stdlib only, no path mechanism

def test_runbook_import_anchors_are_environment_only_divergence():
    lines = [l for l in DOC.splitlines() if re.search(r"\bimport\b", l)]
    assert lines == [
        'python3 -c "import cv2, numpy; from gz.transport13 import Node; '
        'from gz.sim8 import Server; print(\'python imports OK\')"',
        "import json",
    ]
    assert "seed_gate" not in DOC  # script itself unnamed in RUNBOOK
    for absent in ("cv2", "numpy", "gz"):
        assert absent not in SRC  # doc env imports are not script imports

def test_module_name_doc_presence_divergence():
    present = {m for m in ("__future__", "annotations", "argparse", "csv",
                           "json", "math", "re", "sys", "tempfile",
                           "dataclasses", "pathlib", "typing")
               if re.search(r"\b" + re.escape(m) + r"\b", DOC)}
    # csv/json occur as file-format words (and json in the env check),
    # never as seed_gate import anchors; every other name is absent.
    assert present == {"csv", "json"}

def test_gate_anchors_kept_separate_from_imports():
    assert "DEFAULT_SEEDS = (7, 42)" in SRC
    assert "DEFAULT_CAP = 1.40" in SRC
    assert "1.40 N·m" in DOC and "6/6 verified" in DOC
    assert "seeds" in DOC and "42" in DOC
