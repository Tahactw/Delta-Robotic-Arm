"""Static parity contract (#2890): scripts/control.py docstring
count/kind roots vs CONTROL.md control docstring anchors.

Pins the exact AST Module/ClassDef/FunctionDef/AsyncFunctionDef docstring
count (via ast.get_docstring with clean=False, raw text), kind roots, line-count roots, total
docstring chars and per-docstring roots (kind, owner name, position,
async flag, line count, char count, sha256 of the docstring text) in
control.py, and the documented ``control docstring`` anchor occurrences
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
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_DOCSTRING_COUNT = 15
EXPECTED_KIND_ROOTS = {'class': 8, 'function': 6, 'module': 1}
EXPECTED_LINE_COUNT_ROOTS = {'1': 4, '5': 2, '7': 2, '8': 3, '9': 1, '10': 1, '16': 1, '36': 1}
EXPECTED_TOTAL_CHARS = 6847
EXPECTED_DOCSTRING_ROOTS = [('module', '<module>', 1, 0, False, 36, 2288, '9451ab6d14a42d7182145d20b80d684c727c050d94c675f0e92e25e84f4f03a6'), ('function', '_require_finite', 44, 0, False, 8, 408, 'a14b64151d6f6171cc00fa014a8d6c4fbff05f7fbb658d1f8f224d934675f779'), ('class', 'SCurveProfile', 61, 0, False, 8, 426, 'be85d77b68fc4c601c491181261b45540211f5ac06cee092850ee4f293f84188'), ('function', '_solve', 93, 4, False, 1, 63, '006cf1b286737fb39bc8b8422dbd753887720b4a49d0c897617a65d88acaf810'), ('function', 'move_duration', 139, 0, False, 8, 395, 'b18e0760947c56eef9b4def5ad597961883e6e2a039a271c86f9888c69eb0d67'), ('class', 'PathSegment', 153, 0, False, 5, 196, '96e7fdce7caaed78e715c879fbeb8d4cd88c0c26d6668b660ddc4e2e26f61f46'), ('class', 'FeedforwardParams', 182, 0, False, 5, 296, '0794d9e9fbc31b930f841271de93b325a059c7b6ece4f134e594b740954dcf4a'), ('function', 'gravity_inertia_feedforward', 198, 0, False, 9, 477, 'ae3967dc3fa9aa1bdacf7bd061941208c627cfe2a3ed810052612d4de6d78103'), ('class', 'TorqueController', 226, 0, False, 7, 341, '0b646af616052262ec6cbed017dcca82809c793bdb2ac5e162964e0093413b9f'), ('class', 'BacklashCompensator', 274, 0, False, 7, 340, '5b899e69d8403c6205e1c8ecde05f511c5a70ab69bb1bcd4fa82b314f204f840'), ('class', 'DropPlanner', 303, 0, False, 10, 576, '7bf6fb1cf664535041f92e2d2c8344b226bcc7ab0b0c621ba176ba20d9cec41c'), ('class', 'PhaseLogger', 353, 0, False, 1, 64, '482d5ce148e45ca558f32031a6264324ce6fcabce303cf13565a2574579674dd'), ('class', 'ActuatorModel', 387, 0, False, 16, 862, '21c94c94db91dbd28e8363f73df7db52fb430f24101c70b5f6782010ef02fc5b'), ('function', '_validate_q', 425, 4, False, 1, 54, 'd556f30af2ff237e6de8234ee6d3d612d450a349ab43a8d3f8f65998df0547bb'), ('function', 'step', 444, 4, False, 1, 61, '26f3fec7bc7bc3256902c9d3b13d9c4c92018babb56d4a0330fd3f8b788c3f61')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_DOCSTRING_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 15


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
    return re.findall(r"control docstring", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_docstring_occurrences():
    return len(re.findall(r"docstring", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_docstring_count_exact():
    assert len(docstring_roots()) == EXPECTED_DOCSTRING_COUNT


def test_control_docstring_kind_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[0] for r in docstring_roots()).items())}
    assert roots == EXPECTED_KIND_ROOTS


def test_control_docstring_line_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[5] for r in docstring_roots()).items())}
    assert roots == EXPECTED_LINE_COUNT_ROOTS


def test_control_docstring_total_chars_exact():
    assert sum(r[6] for r in docstring_roots()) == EXPECTED_TOTAL_CHARS


def test_control_docstring_roots_exact():
    assert docstring_roots() == EXPECTED_DOCSTRING_ROOTS


def test_control_doc_docstring_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_docstring_occurrences_exact():
    assert doc_docstring_occurrences() == EXPECTED_DOC_DOCSTRING_OCCURRENCES


def test_control_docstring_parity_gap_pinned():
    assert len(docstring_roots()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
