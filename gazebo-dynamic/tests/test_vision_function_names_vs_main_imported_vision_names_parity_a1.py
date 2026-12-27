"""Static parity contract (#1197): scripts/vision.py function
names vs scripts/main.py imported vision names.

vision.py defines 13 functions and 2 classes (Tracker,
RunMetrics).  main.py imports detect (as _detect), detect_timed,
Tracker, RunMetrics, select_target, HSV_RANGES and
apply_camera_realism from vision.  Every imported name exists in
vision.py; HSV_RANGES is a dict, not a function/class; the other
vision functions are not imported by main.py.  Pinned exactly.
Stdlib only; parsed as AST, target code never imported/executed.
"""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VISION = ROOT / "scripts" / "vision.py"
MAIN = ROOT / "scripts" / "main.py"

VISION_FUNCTIONS = [
    "expected_blob_area", "pixel_to_world", "world_to_pixel",
    "_circular_hue_stats", "build_hsv_ranges", "sample_hsv",
    "apply_camera_realism", "_shape_metrics", "detect",
    "detect_timed", "select_target", "evaluate_detections",
    "count_id_switches",
]
VISION_CLASSES = ["Tracker", "RunMetrics"]
MAIN_IMPORTS = [
    ("detect", "_detect"), ("detect_timed", None),
    ("Tracker", None), ("RunMetrics", None),
    ("select_target", None), ("HSV_RANGES", None),
    ("apply_camera_realism", None),
]


def vision_defs():
    tree = ast.parse(VISION.read_text())
    functions = [n.name for n in tree.body
                 if isinstance(n, ast.FunctionDef)]
    classes = [n.name for n in tree.body
               if isinstance(n, ast.ClassDef)]
    assigns = [t.id for n in tree.body if isinstance(n, ast.Assign)
               for t in n.targets if isinstance(t, ast.Name)]
    return functions, classes, assigns


def main_vision_imports():
    tree = ast.parse(MAIN.read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == "vision":
            return [(a.name, a.asname) for a in node.names]
    raise AssertionError("no vision import in main.py")


def test_vision_function_and_class_names_exact():
    functions, classes, _ = vision_defs()
    assert functions == VISION_FUNCTIONS
    assert classes == VISION_CLASSES


def test_main_imported_vision_names_exact():
    assert main_vision_imports() == MAIN_IMPORTS


def test_import_parity_and_divergence():
    functions, classes, assigns = vision_defs()
    imported = {name for name, _ in main_vision_imports()}
    assert imported <= set(functions) | set(classes) | set(assigns)
    # HSV_RANGES is the one imported name that is not callable def.
    assert imported - set(functions) - set(classes) == {"HSV_RANGES"}
    assert "HSV_RANGES" in assigns
    assert set(functions) - imported == {
        "expected_blob_area", "pixel_to_world", "world_to_pixel",
        "_circular_hue_stats", "build_hsv_ranges", "sample_hsv",
        "_shape_metrics", "evaluate_detections",
        "count_id_switches",
    }
