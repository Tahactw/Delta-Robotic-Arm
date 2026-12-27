"""Static parity contract for Issue #1501 (Agent 1).

Pins vision.py module-level constant assignment target names against CONTROL.md
vision constant anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_CONSTANT_TARGETS = ['CAM_POS', 'FX', 'FY', 'CUBE_TOP_Z', 'CUBE_SIZE_M', 'M_PER_PX', 'HSV_RANGES', 'MIN_SIDE_M', 'MAX_SIDE_M', 'MAX_ASPECT', 'MIN_EXTENT', 'MIN_SOLIDITY', 'MERGED_AREA_FACTOR']
EXPECTED_DOC_NAME_ANCHOR_COUNTS = {'CAM_POS': 0, 'FX': 0, 'FY': 0, 'CUBE_TOP_Z': 0, 'CUBE_SIZE_M': 0, 'M_PER_PX': 0, 'HSV_RANGES': 0, 'MIN_SIDE_M': 0, 'MAX_SIDE_M': 0, 'MAX_ASPECT': 0, 'MIN_EXTENT': 0, 'MIN_SOLIDITY': 0, 'MERGED_AREA_FACTOR': 0}
EXPECTED_DOC_CONSTANT_WORD_COUNT = 2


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
