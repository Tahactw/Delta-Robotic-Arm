"""Static parity contract (#3823): scripts/control.py identifier-case
distribution/roots vs documented identifier-case anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order): total, distinct,
case buckets, first sorted distinct examples per bucket, first/last
identifiers, a SHA-256 digest of the full ordered identifier stream, and
documented ``identifier-case`` anchors in Markdown under gazebo-dynamic/
(exact empty set; no ``identifier-case`` occurrence at all).
Classification priority: dunder (len>4, starts+ends ``__``); private
(starts ``_``); UPPER (all alphabetic chars upper); lower_snake (all
alphabetic chars lower, contains ``_``); lower (all alphabetic chars
lower, no ``_``); PascalCase (no ``_``, first char upper, contains a
lower alphabetic char); mixed (anything else).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 958
EXPECTED_DISTINCT = 181
EXPECTED_BUCKETS = {'PascalCase': 24, 'UPPER': 3, 'dunder': 6, 'lower': 747, 'lower_snake': 100, 'private': 78}
EXPECTED_EXAMPLES = {'PascalCase': ['ActuatorModel', 'BacklashCompensator', 'DropPlanner'], 'UPPER': ['TORQUE_CAP_NM'], 'dunder': ['__init__'], 'lower': ['a', 'abs', 'acc'], 'lower_snake': ['accel_dist', 'closure_error', 'cube_size'], 'private': ['_', '_applied', '_buffer']}
EXPECTED_FIRST = 'TORQUE_CAP_NM'
EXPECTED_LAST = 'applied'
EXPECTED_STREAM_SHA256 = "c2a2ef78d2393fe04204c4966c5e272beb6a09db8c789450ed4bf075d947ec06"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 958


def classify(identifier):
    alpha = [c for c in identifier if c.isalpha()]
    if len(identifier) > 4 and identifier.startswith("__") \
            and identifier.endswith("__"):
        return "dunder"
    if identifier.startswith("_"):
        return "private"
    if alpha and all(c.isupper() for c in alpha):
        return "UPPER"
    if alpha and all(c.islower() for c in alpha) and "_" in identifier:
        return "lower_snake"
    if alpha and all(c.islower() for c in alpha):
        return "lower"
    if "_" not in identifier and identifier[0].isupper() \
            and any(c.islower() for c in alpha):
        return "PascalCase"
    return "mixed"


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

    def walk(node):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                               ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return out


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control identifier-case", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-case", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_case_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_control_identifier_case_buckets_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(classify(x) for x in ids).items())) \
        == EXPECTED_BUCKETS


def test_control_identifier_case_examples_exact():
    ids = identifier_stream()
    examples = {b: sorted({x for x in ids if classify(x) == b})[:3]
                 for b in EXPECTED_BUCKETS}
    assert examples == EXPECTED_EXAMPLES


def test_control_identifier_case_buckets_consistent():
    assert sum(EXPECTED_BUCKETS.values()) == EXPECTED_TOTAL
    assert set(EXPECTED_EXAMPLES) == set(EXPECTED_BUCKETS)
    for bucket, examples in EXPECTED_EXAMPLES.items():
        assert examples == sorted(examples)
        assert all(classify(x) == bucket for x in examples)


def test_control_identifier_case_classify_priority():
    assert classify("__init__") == "dunder"
    assert classify("_private") == "private"
    assert classify("TORQUE_CAP") == "UPPER"
    assert classify("lower_snake") == "lower_snake"
    assert classify("lower") == "lower"
    assert classify("PascalCase") == "PascalCase"
    assert classify("mixedCase") == "mixed"


def test_control_identifier_case_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_case_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
