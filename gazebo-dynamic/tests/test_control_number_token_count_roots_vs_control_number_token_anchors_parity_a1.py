"""Static parity contract (#3313): scripts/control.py number-token
count/roots vs CONTROL.md control number-token anchors.

Pins exact tokenize NUMBER tokens (classify in order hex 0x / oct 0o /
bin 0b / complex trailing j / float containing '.' or exponent e/E /
else int, underscores stripped for classification): total/distinct,
int/float split, hex/oct/bin/complex zeros, underscore-separated count,
singletons, top-10 tokens, positions/roots in source order, and
documented ``control number-token`` anchors in CONTROL.md (exact empty set;
no ``number-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL = 133
EXPECTED_DISTINCT = 29
EXPECTED_INT = 54
EXPECTED_FLOAT = 79
EXPECTED_HEX = 0
EXPECTED_OCT = 0
EXPECTED_BIN = 0
EXPECTED_COMPLEX = 0
EXPECTED_UNDERSCORE = 0
EXPECTED_SINGLETONS = 20
EXPECTED_TOP10 = [('0.0', 37), ('0', 33), ('1', 12), ('2.0', 12), ('2', 7), ('1.0', 5), ('3.0', 3), ('0.5', 2), ('3', 2), ('0.0005', 1)]
EXPECTED_POSITIONS = [(41, 16), (72, 19), (72, 32), (72, 45), (74, 20), (74, 39), (74, 47), (78, 16), (80, 28), (81, 58), (86, 38), (86, 59), (87, 39), (88, 68), (102, 17), (103, 29), (103, 46), (104, 11), (105, 32), (109, 16), (109, 40), (112, 16), (113, 16), (113, 33), (114, 41), (114, 53), (115, 36), (115, 42), (118, 21), (118, 35), (118, 41), (118, 47), (118, 52), (121, 36), (122, 20), (122, 25), (122, 30), (122, 35), (124, 35), (124, 40), (124, 45), (125, 20), (129, 28), (129, 46), (129, 65), (129, 69), (130, 28), (130, 49), (133, 28), (136, 31), (136, 36), (136, 41), (148, 15), (150, 15), (150, 21), (166, 38), (166, 46), (166, 51), (166, 56), (188, 28), (189, 27), (190, 31), (191, 22), (192, 27), (193, 26), (194, 21), (195, 21), (209, 15), (209, 71), (211, 55), (212, 41), (235, 34), (240, 23), (242, 24), (243, 30), (244, 26), (251, 17), (261, 44), (268, 37), (268, 44), (285, 27), (287, 26), (293, 19), (294, 30), (295, 21), (296, 31), (297, 58), (316, 24), (317, 44), (317, 72), (318, 25), (320, 22), (320, 58), (322, 31), (323, 35), (326, 32), (327, 39), (329, 52), (330, 65), (331, 50), (332, 44), (332, 57), (333, 44), (333, 57), (342, 19), (366, 27), (366, 43), (366, 64), (368, 32), (370, 38), (405, 29), (405, 52), (405, 70), (406, 34), (406, 50), (415, 24), (415, 48), (415, 69), (416, 39), (416, 59), (421, 18), (432, 26), (441, 18), (448, 16), (459, 44), (459, 47), (459, 63), (460, 38), (460, 41), (466, 17), (468, 16), (468, 37), (468, 44)]
EXPECTED_ROOTS = ['1.40', '0', '0', '0', '1.0', '0', '1.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '2.0', '2.0', '2.0', '2.0', '2.0', '2', '3.0', '2.0', '2', '4.0', '2.0', '0.0', '0.0', '2.0', '1.0', '3.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.0', '0.5', '2', '3', '6.0', '0.5', '2', '0.0', '0.0', '0.0', '0.0', '0', '0.35', '1.875', '0', '0.0', '0.0', '0.0', '0.112', '0.06495', '0.0008', '0.019', '0.055', '0.05', '0.1299', '9.81', '2.0', '3.0', '2', '2', '0.0', '0', '0.0', '0.0', '0.0', '0', '0', '0', '0.0', '0', '0', '0', '1', '0', '1', '2.0', '0.004', '2.0', '2', '0', '1', '1', '1', '0', '1', '0.0', '2.0', '0', '1', '0', '0', '1', '1', '0', '0', '0', '0.0', '1', '1', '0.03', '8.0', '0.001', '0.0005', '0.01', '0', '0', '0', '0', '0', '0.0', '3', '0.0', '0', '0', '0', '1e-12', '0', '1', '0', '1.0', '0', '1.0']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 133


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
    return re.findall(r"control number-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"number-token", DOC.read_text(), flags=re.IGNORECASE))


def test_control_number_total_exact():
    assert len(number_tokens()) == EXPECTED_TOTAL


def test_control_number_distinct_exact():
    assert len(set(t.string for t in number_tokens())) == EXPECTED_DISTINCT


def test_control_number_int_float_split_exact():
    assert (kind_count("int"), kind_count("float")) == (EXPECTED_INT, EXPECTED_FLOAT)


def test_control_number_base_complex_zeros_exact():
    assert (kind_count("hex"), kind_count("oct"), kind_count("bin"),
            kind_count("complex")) == (EXPECTED_HEX, EXPECTED_OCT,
                                       EXPECTED_BIN, EXPECTED_COMPLEX)


def test_control_number_underscore_exact():
    assert sum(1 for t in number_tokens() if "_" in t.string) == EXPECTED_UNDERSCORE


def test_control_number_singletons_exact():
    counts = Counter(t.string for t in number_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_SINGLETONS


def test_control_number_top10_exact():
    counts = Counter(t.string for t in number_tokens())
    top10 = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top10 == EXPECTED_TOP10


def test_control_number_positions_exact():
    assert [t.start for t in number_tokens()] == EXPECTED_POSITIONS


def test_control_number_roots_exact():
    assert [t.string for t in number_tokens()] == EXPECTED_ROOTS


def test_control_doc_number_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(number_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
