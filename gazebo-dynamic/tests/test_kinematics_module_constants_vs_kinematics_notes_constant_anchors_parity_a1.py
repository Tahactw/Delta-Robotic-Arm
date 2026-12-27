"""Static parity contract for Issue #1499 (Agent 1).

Pins kinematics.py module-level constant assignment target names against KINEMATICS_NOTES.md
kinematics constant anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_CONSTANT_TARGETS = ['ZB', 'PHIS']
EXPECTED_DOC_NAME_ANCHOR_COUNTS = {'ZB': 2, 'PHIS': 1}
EXPECTED_DOC_CONSTANT_WORD_COUNT = 0


def _module_constant_targets():
    tree = ast.parse(SOURCE.read_text(encoding="utf-8"))
    names = []
    for node in tree.body:
        targets = []
        if isinstance(node, ast.Assign):
            targets = list(node.targets)
        elif isinstance(node, ast.AnnAssign):
            targets = [node.target]
        for target in targets:
            if isinstance(target, ast.Name) and re.fullmatch(r"[A-Z][A-Z0-9_]*", target.id):
                names.append(target.id)
    return names


def test_module_constant_assignment_targets_exact():
    assert _module_constant_targets() == EXPECTED_CONSTANT_TARGETS


def test_doc_constant_name_anchors_exact():
    text = DOC.read_text(encoding="utf-8")
    counts = {name: len(re.findall(r"\b" + name + r"\b", text)) for name in EXPECTED_CONSTANT_TARGETS}
    assert counts == EXPECTED_DOC_NAME_ANCHOR_COUNTS


def test_doc_constant_word_count_exact():
    text = DOC.read_text(encoding="utf-8")
    assert len(re.findall(r"\bconstants?\b", text, re.IGNORECASE)) == EXPECTED_DOC_CONSTANT_WORD_COUNT
