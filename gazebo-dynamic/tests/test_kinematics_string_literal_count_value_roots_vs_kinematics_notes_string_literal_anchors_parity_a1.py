"""Static parity contract (#3011): scripts/kinematics.py string-literal
count/value roots vs KINEMATICS_NOTES.md kinematics string-literal anchors.

Pins the exact string-literal count (AST Constant str), unique-value
count, empty/single-char counts, max length and per-literal roots
(position, length, sha256 of the value) in kinematics.py, and the
documented ``kinematics string-literal`` anchor occurrences in KINEMATICS_NOTES.md
(exact set as it stands), so the code/doc state is pinned exactly.
Stdlib only; parsed as AST/text, the target script is never imported
or executed.
"""
import ast
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_STRING_LITERAL_COUNT = 8
EXPECTED_UNIQUE_VALUE_COUNT = 5
EXPECTED_EMPTY_COUNT = 0
EXPECTED_SINGLE_CHAR_COUNT = 0
EXPECTED_MAX_LENGTH = 321
EXPECTED_STRING_LITERAL_ROOTS = [(6, 4, 321, '1ceed1fe7045d6e218cc4e7c39167f1deb2f584372afc8bd7cbe3189d869d297'), (13, 27, 14, '3e12b83ff96dd76f10e13ea2dbfc54297479818f200226bffc66a3f6ef564ee4'), (13, 44, 35, 'da2d09854ce239f018a46e42819f036cf7725af8d0ea6137aed6814568b97a3c'), (27, 44, 12, '4140afba652d6fe8a3f92be848225ea8998d49d39f36c798a39674bfbc7fabc7'), (31, 42, 12, '4140afba652d6fe8a3f92be848225ea8998d49d39f36c798a39674bfbc7fabc7'), (33, 43, 12, '4140afba652d6fe8a3f92be848225ea8998d49d39f36c798a39674bfbc7fabc7'), (45, 55, 12, '4140afba652d6fe8a3f92be848225ea8998d49d39f36c798a39674bfbc7fabc7'), (47, 13, 8, '4d15359242e0c81d5ffecca8ffab7964a02b96b065d0d7e4d1819f009bfa3105')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_STRING_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 8


def string_literal_roots():
    tree = ast.parse(SCRIPT.read_text())
    roots = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and                 isinstance(node.value, str):
            roots.append((node.lineno, node.col_offset,
                          len(node.value),
                          hashlib.sha256(
                              node.value.encode()).hexdigest()))
    return sorted(roots)


def doc_anchors():
    return re.findall(r"kinematics string-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_string_literal_occurrences():
    return len(re.findall(r"string-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_string_literal_count_exact():
    assert len(string_literal_roots()) ==         EXPECTED_STRING_LITERAL_COUNT


def test_kinematics_string_literal_unique_value_count_exact():
    assert len({r[3] for r in string_literal_roots()}) ==         EXPECTED_UNIQUE_VALUE_COUNT


def test_kinematics_string_literal_empty_count_exact():
    assert sum(1 for r in string_literal_roots()
               if r[2] == 0) == EXPECTED_EMPTY_COUNT


def test_kinematics_string_literal_single_char_count_exact():
    assert sum(1 for r in string_literal_roots()
               if r[2] == 1) == EXPECTED_SINGLE_CHAR_COUNT


def test_kinematics_string_literal_max_length_exact():
    assert max((r[2] for r in string_literal_roots()),
               default=0) == EXPECTED_MAX_LENGTH


def test_kinematics_string_literal_roots_exact():
    assert string_literal_roots() == EXPECTED_STRING_LITERAL_ROOTS


def test_kinematics_doc_string_literal_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_string_literal_occurrences_exact():
    assert doc_string_literal_occurrences() ==         EXPECTED_DOC_STRING_LITERAL_OCCURRENCES


def test_kinematics_string_literal_parity_gap_pinned():
    assert len(string_literal_roots()) - len(doc_anchors()) ==         EXPECTED_PARITY_GAP
