"""Static parity contract (#2891): scripts/kinematics.py docstring
count/kind roots vs KINEMATICS_NOTES.md kinematics docstring anchors.

Pins the exact AST Module/ClassDef/FunctionDef/AsyncFunctionDef docstring
count (via ast.get_docstring with clean=False, raw text), kind roots, line-count roots, total
docstring chars and per-docstring roots (kind, owner name, position,
async flag, line count, char count, sha256 of the docstring text) in
kinematics.py, and the documented ``kinematics docstring`` anchor occurrences
in KINEMATICS_NOTES.md (exact set as it stands), so the code/doc state is pinned
exactly. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_DOCSTRING_COUNT = 1
EXPECTED_KIND_ROOTS = {'function': 1}
EXPECTED_LINE_COUNT_ROOTS = {'5': 1}
EXPECTED_TOTAL_CHARS = 321
EXPECTED_DOCSTRING_ROOTS = [('function', 'ik', 5, 0, False, 5, 321, '1ceed1fe7045d6e218cc4e7c39167f1deb2f584372afc8bd7cbe3189d869d297')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_DOCSTRING_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1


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
    return re.findall(r"kinematics docstring", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_docstring_occurrences():
    return len(re.findall(r"docstring", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_docstring_count_exact():
    assert len(docstring_roots()) == EXPECTED_DOCSTRING_COUNT


def test_kinematics_docstring_kind_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[0] for r in docstring_roots()).items())}
    assert roots == EXPECTED_KIND_ROOTS


def test_kinematics_docstring_line_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[5] for r in docstring_roots()).items())}
    assert roots == EXPECTED_LINE_COUNT_ROOTS


def test_kinematics_docstring_total_chars_exact():
    assert sum(r[6] for r in docstring_roots()) == EXPECTED_TOTAL_CHARS


def test_kinematics_docstring_roots_exact():
    assert docstring_roots() == EXPECTED_DOCSTRING_ROOTS


def test_kinematics_doc_docstring_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_docstring_occurrences_exact():
    assert doc_docstring_occurrences() == EXPECTED_DOC_DOCSTRING_OCCURRENCES


def test_kinematics_docstring_parity_gap_pinned():
    assert len(docstring_roots()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
