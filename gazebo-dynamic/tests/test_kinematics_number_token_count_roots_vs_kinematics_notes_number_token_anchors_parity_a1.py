"""Static parity contract (#3314): scripts/kinematics.py number-token
count/roots vs KINEMATICS_NOTES.md kinematics number-token anchors.

Pins exact tokenize NUMBER tokens (classify in order hex 0x / oct 0o /
bin 0b / complex trailing j / float containing '.' or exponent e/E /
else int, underscores stripped for classification): total/distinct,
int/float split, hex/oct/bin/complex zeros, underscore-separated count,
singletons, top-10 tokens, positions/roots in source order, and
documented ``kinematics number-token`` anchors in KINEMATICS_NOTES.md (exact empty set;
no ``number-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TOTAL = 47
EXPECTED_DISTINCT = 21
EXPECTED_INT = 25
EXPECTED_FLOAT = 22
EXPECTED_HEX = 0
EXPECTED_OCT = 0
EXPECTED_BIN = 0
EXPECTED_COMPLEX = 0
EXPECTED_UNDERSCORE = 0
EXPECTED_SINGLETONS = 14
EXPECTED_TOP10 = [('2', 12), ('0', 11), ('0.', 2), ('0.0', 2), ('0.08', 2), ('0.25', 2), ('1e-12', 2), ('0.0347', 1), ('0.05', 1), ('0.07465', 1)]
EXPECTED_POSITIONS = [(2, 17), (2, 26), (2, 34), (2, 42), (3, 5), (4, 19), (4, 24), (4, 30), (12, 19), (16, 48), (17, 29), (17, 31), (22, 24), (23, 49), (28, 30), (28, 38), (28, 41), (29, 17), (29, 25), (29, 33), (29, 42), (29, 48), (30, 17), (30, 25), (31, 16), (32, 21), (33, 17), (34, 21), (40, 39), (43, 48), (43, 50), (43, 52), (48, 15), (48, 17), (48, 19), (48, 26), (48, 31), (48, 33), (48, 41), (48, 46), (48, 51), (48, 58), (48, 60), (48, 62), (49, 48), (51, 48), (52, 50)]
EXPECTED_ROOTS = ['0.07465', '0.0347', '0.1299', '0.3157', '0.62', '90.', '210.', '330.', '3', '0.', '0', '0', '2', '0.', '2', '2', '0.0', '2', '2', '2', '2', '2', '2', '2', '1e-12', '2', '1e-12', '0.0', '0', '0', '0', '1.', '0', '0', '0.32', '0.08', '0', '0.28', '0.08', '0.05', '0.25', '0', '0', '0.25', '2', '0', '5']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 47


def classify(s):
    t = s.replace("_", "").lower()
    if t.startswith("0x"):
        return "hex"
    if t.startswith("0o"):
        return "oct"
    if t.startswith("0b"):
        return "bin"
    if t.endswith("j"):
        return "complex"
    if "." in t or "e" in t:
        return "float"
    return "int"


def number_tokens():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    return [t for t in toks if t.type == tokenize.NUMBER]


def kind_count(kind):
    return sum(1 for t in number_tokens() if classify(t.string) == kind)


def doc_anchors():
    return re.findall(r"kinematics number-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"number-token", DOC.read_text(), flags=re.IGNORECASE))


def test_kinematics_number_total_exact():
    assert len(number_tokens()) == EXPECTED_TOTAL


def test_kinematics_number_distinct_exact():
    assert len(set(t.string for t in number_tokens())) == EXPECTED_DISTINCT


def test_kinematics_number_int_float_split_exact():
    assert (kind_count("int"), kind_count("float")) == (EXPECTED_INT, EXPECTED_FLOAT)


def test_kinematics_number_base_complex_zeros_exact():
    assert (kind_count("hex"), kind_count("oct"), kind_count("bin"),
            kind_count("complex")) == (EXPECTED_HEX, EXPECTED_OCT,
                                       EXPECTED_BIN, EXPECTED_COMPLEX)


def test_kinematics_number_underscore_exact():
    assert sum(1 for t in number_tokens() if "_" in t.string) == EXPECTED_UNDERSCORE


def test_kinematics_number_singletons_exact():
    counts = Counter(t.string for t in number_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_SINGLETONS


def test_kinematics_number_top10_exact():
    counts = Counter(t.string for t in number_tokens())
    top10 = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top10 == EXPECTED_TOP10


def test_kinematics_number_positions_exact():
    assert [t.start for t in number_tokens()] == EXPECTED_POSITIONS


def test_kinematics_number_roots_exact():
    assert [t.string for t in number_tokens()] == EXPECTED_ROOTS


def test_kinematics_doc_number_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(number_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
