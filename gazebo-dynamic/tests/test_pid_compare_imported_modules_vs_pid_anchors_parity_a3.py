"""#1408 pid_compare.py imported top-level modules vs PID.md anchors (static).

AST/text only; target code is never imported or executed. Divergence is
pinned exactly: PID.md names no import statement, and matplotlib is a
nested (function-level) import, not a top-level one. Bench is analytic;
PD seed 42 is not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
TREE = ast.parse(SRC)
TOP = [n for n in TREE.body if isinstance(n, (ast.Import, ast.ImportFrom))]

def test_exact_top_level_imports_in_order():
    got = [(type(n).__name__, getattr(n, "module", None),
            [(a.name, a.asname) for a in n.names]) for n in TOP]
    assert got == [
        ("Import", None, [("argparse", None), ("csv", None),
                          ("json", None), ("math", None),
                          ("os", None), ("sys", None)]),
        ("ImportFrom", "control",
         [("TorqueController", None), ("FeedforwardParams", None),
          ("TORQUE_CAP_NM", None)]),
    ]
    assert all(getattr(n, "level", 0) == 0 for n in TOP)
    assert "sys.path.insert(0, os.path.dirname(__file__))" in SRC

def test_matplotlib_is_nested_not_top_level():
    nested = [n for n in ast.walk(TREE)
              if isinstance(n, (ast.Import, ast.ImportFrom)) and n not in TOP]
    got = [[(a.name, a.asname) for a in n.names] for n in nested]
    assert got == [[("matplotlib", None)],
                   [("matplotlib.pyplot", "plt")]]
    assert 'matplotlib.use("Agg")' in SRC
    assert "matplotlib" not in {a.name for n in TOP for a in n.names}

def test_doc_has_no_import_anchor_divergence():
    assert not [l for l in DOC.splitlines() if re.search(r"\bimport\b", l)]
    assert "pid_compare.py" in DOC  # script named, its imports are not
    present = {m for m in ("argparse", "csv", "json", "math", "os", "sys",
                           "control", "matplotlib", "plt",
                           "TorqueController", "FeedforwardParams",
                           "TORQUE_CAP_NM")
               if re.search(r"\b" + m + r"\b", DOC)}
    # csv/json/control/FeedforwardParams occur as prose/file words only,
    # never as import anchors; the other imported names and matplotlib
    # are absent from the doc.
    assert present == {"csv", "json", "control", "FeedforwardParams"}

def test_control_is_the_only_local_top_level_import():
    stdlib = {"argparse", "csv", "json", "math", "os", "sys"}
    modules = {(getattr(n, "module", None) or a.name).split(".")[0]
               for n in TOP for a in n.names}
    assert modules - stdlib == {"control"}
    for name in ("TorqueController", "FeedforwardParams", "TORQUE_CAP_NM"):
        assert SRC.count(name) >= 2  # imported and used

def test_pid_anchors_kept_separate_from_imports():
    assert "kp=8, kd=0.55, ki=1.2" in DOC and "ki=0" in DOC
    assert "hard cap 1.40 N·m" in DOC
    assert "integral clamp ±0.03" in DOC and "0.036 N·m" in DOC
    assert "PD seed 42 | interrupted by VM restart, not claimed" in DOC
    assert "KP, KD, KI_PID = 8.0, 0.55, 1.2" in SRC
    assert "INTEGRAL_CLAMP = 0.03" in SRC
