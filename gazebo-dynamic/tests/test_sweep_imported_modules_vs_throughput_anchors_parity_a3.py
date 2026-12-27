"""#1406 sweep.py imported top-level modules vs THROUGHPUT.md anchors (static).

AST/text only; target code is never imported or executed. Divergence is
pinned exactly: the doc names no import statement, so most imported
module names have no doc anchor.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
TREE = ast.parse(SRC)
TOP = [n for n in TREE.body if isinstance(n, (ast.Import, ast.ImportFrom))]

def test_exact_top_level_imports_in_order():
    got = [(type(n).__name__, getattr(n, "module", None),
            [(a.name, a.asname) for a in n.names]) for n in TOP]
    assert got == [
        ("Import", None, [("argparse", None)]),
        ("Import", None, [("csv", None)]),
        ("Import", None, [("itertools", None)]),
        ("Import", None, [("json", None)]),
        ("Import", None, [("os", None)]),
        ("Import", None, [("subprocess", None)]),
        ("Import", None, [("sys", None)]),
        ("Import", None, [("time", None)]),
        ("Import", None, [("scenario", "sc_mod")]),
        ("Import", None, [("score_run", None)]),
    ]
    assert all("." not in a.name for n in TOP for a in n.names)
    assert not any(isinstance(n, ast.ImportFrom) for n in TOP)

def test_no_nested_imports_and_sys_path_mechanism():
    nested = [n for n in ast.walk(TREE)
              if isinstance(n, (ast.Import, ast.ImportFrom)) and n not in TOP]
    assert nested == []
    assert "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))" in SRC
    assert SRC.count("noqa: E402") == 2  # scenario/score_run after path insert

def test_doc_has_no_import_anchor_divergence():
    assert not [l for l in DOC.splitlines() if re.search(r"\bimport\b", l)]
    assert "sweep.py" in DOC  # script named, its imports are not
    present = {m for m in ("argparse", "csv", "itertools", "json", "os",
                           "subprocess", "sys", "time", "scenario",
                           "score_run", "sc_mod")
               if re.search(r"\b" + m + r"\b", DOC)}
    # csv/json/time/scenario/score_run occur as prose/file words only,
    # never as import anchors; the rest and the alias are absent.
    assert present == {"csv", "json", "time", "scenario", "score_run"}

def test_local_modules_are_the_only_non_stdlib_imports():
    stdlib = {"argparse", "csv", "itertools", "json", "os",
              "subprocess", "sys", "time"}
    local = {a.name for n in TOP for a in n.names} - stdlib
    assert local == {"scenario", "score_run"}
    assert "sc_mod." in SRC and "score_run." in SRC
    # bare scenario. occurs only in the docstring, never as code use
    assert SRC.replace("sc_mod.", "").count("scenario.") == 2
    assert SRC.count("scenario.analytic_point") == 2

def test_measured_anchors_kept_separate_from_imports():
    # Dash gate record in the doc; not re-measured here.
    assert "MEASURED-VERIFIED 12/12" in DOC
    assert "cycle 10.36 s/cube" in DOC and "saturation 0.79%" in DOC
    assert "13.0 cubes/min claim are withdrawn" in DOC
    # same measured anchor is quoted in the sweep.py docstring only
    assert SRC.count("cycle 10.36 s/cube, saturation 0.79%") == 1
