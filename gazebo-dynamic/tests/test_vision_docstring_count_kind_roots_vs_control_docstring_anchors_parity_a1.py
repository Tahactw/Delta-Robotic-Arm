"""Static parity contract (#2892): scripts/vision.py docstring
count/kind roots vs CONTROL.md vision docstring anchors.

Pins the exact AST Module/ClassDef/FunctionDef/AsyncFunctionDef docstring
count (via ast.get_docstring with clean=False, raw text), kind roots, line-count roots, total
docstring chars and per-docstring roots (kind, owner name, position,
async flag, line count, char count, sha256 of the docstring text) in
vision.py, and the documented ``vision docstring`` anchor occurrences
in CONTROL.md (exact set as it stands), so the code/doc state is pinned
exactly. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_DOCSTRING_COUNT = 16
EXPECTED_KIND_ROOTS = {'class': 2, 'function': 13, 'module': 1}
EXPECTED_LINE_COUNT_ROOTS = {'1': 5, '2': 1, '3': 1, '6': 1, '7': 2, '8': 1, '9': 1, '10': 1, '11': 1, '17': 1, '43': 1}
EXPECTED_TOTAL_CHARS = 6937
EXPECTED_DOCSTRING_ROOTS = [('module', '<module>', 1, 0, False, 43, 2539, '3d44e9dca3dcc4d7650e69662951554648460b74890971e33a5455acc3caa7b5'), ('function', 'expected_blob_area', 97, 0, False, 3, 183, '0bfac305614ec38e0f6e1d4b2f5c8a353deaa5be0c8e40d52c6187cf38f9c741'), ('function', 'pixel_to_world', 109, 0, False, 2, 125, 'c347f3b4a11925902699c43ae292304acf556296832d4ba60786a2d4fff03a36'), ('function', 'world_to_pixel', 121, 0, False, 1, 60, '47f4d9b897959fc648c4ce69025f8408aaceae0abaf6fc4cc51f3a3bc99bc37d'), ('function', '_circular_hue_stats', 134, 0, False, 1, 53, '622755fb949ebb187a090777c0e4c800e985ccdb6c9201ef5af8eaa879b02134'), ('function', 'build_hsv_ranges', 143, 0, False, 9, 457, '13b935c66c313621e171349bb91947ef913fadd35d5a51adcf63004b49a86d52'), ('function', 'sample_hsv', 175, 0, False, 1, 62, '34b5d56157480527c0f2ccd87eb38d03e292e88e411eeb862151246a53bac7ed'), ('function', 'apply_camera_realism', 190, 0, False, 11, 578, 'bf2037e978fb768321c0708181edcd65cce2c6dee0432fb40b7b884a781a544d'), ('function', '_shape_metrics', 233, 0, False, 1, 54, 'a30926e273cc32e6e5e901ddddbb528749e12dc925fe1544befa2cffd4b112d5'), ('function', 'detect', 246, 0, False, 8, 370, '4d2a1123ad8eb2300c0f98a32fcf8daa571dec641a379419c3f94ed5c4bbecee'), ('function', 'detect_timed', 323, 0, False, 1, 47, '1fdb23d3cdecea7ca9d12867deae3f85b9dfce596631c1d628d1d288f6ac4fe7'), ('class', 'Tracker', 334, 0, False, 10, 490, 'f2d374eb19f6453a43db4d9f72cf1b70f669d27d5e0ca8ff1ea60ccc1ece790e'), ('function', 'select_target', 458, 0, False, 17, 970, 'e6631bdf685a23351cc25d94d5c8e35af9f989b48a660c896f57dd3376ebc43f'), ('function', 'evaluate_detections', 503, 0, False, 7, 334, 'c8646d2128ce72b874f041fa0fb30b61e4de528eac799bdc8eb619a3dedf7fb1'), ('function', 'count_id_switches', 543, 0, False, 7, 337, '3fad8ca4b3bc67f4ab72c1bbe748711135410a442faf1e9625dab4041402be65'), ('class', 'RunMetrics', 575, 0, False, 6, 278, 'e88abaab57de1a3a5905e0c754b46e1017551c9dfb3daf95d176e16ed72c9ae6')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_DOCSTRING_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 16


def docstring_roots():
    tree = ast.parse(SCRIPT.read_text())
    roots = []
    module_doc = ast.get_docstring(tree, clean=False)
    if module_doc is not None:
        roots.append(("module", "<module>", 1, 0, False,
                      len(module_doc.splitlines()), len(module_doc),
                      hashlib.sha256(module_doc.encode()).hexdigest()))
    for node in ast.walk(tree):
        if isinstance(node, (ast.ClassDef, ast.FunctionDef,
                             ast.AsyncFunctionDef)):
            doc = ast.get_docstring(node, clean=False)
            if doc is None:
                continue
            kind = "class" if isinstance(node, ast.ClassDef) else "function"
            roots.append((kind, node.name, node.lineno, node.col_offset,
                          isinstance(node, ast.AsyncFunctionDef),
                          len(doc.splitlines()), len(doc),
                          hashlib.sha256(doc.encode()).hexdigest()))
    return sorted(roots, key=lambda r: (r[2], r[3], r[0], r[1]))


def doc_anchors():
    return re.findall(r"vision docstring", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_docstring_occurrences():
    return len(re.findall(r"docstring", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_docstring_count_exact():
    assert len(docstring_roots()) == EXPECTED_DOCSTRING_COUNT


def test_vision_docstring_kind_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[0] for r in docstring_roots()).items())}
    assert roots == EXPECTED_KIND_ROOTS


def test_vision_docstring_line_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[5] for r in docstring_roots()).items())}
    assert roots == EXPECTED_LINE_COUNT_ROOTS


def test_vision_docstring_total_chars_exact():
    assert sum(r[6] for r in docstring_roots()) == EXPECTED_TOTAL_CHARS


def test_vision_docstring_roots_exact():
    assert docstring_roots() == EXPECTED_DOCSTRING_ROOTS


def test_vision_doc_docstring_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_docstring_occurrences_exact():
    assert doc_docstring_occurrences() == EXPECTED_DOC_DOCSTRING_OCCURRENCES


def test_vision_docstring_parity_gap_pinned():
    assert len(docstring_roots()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
