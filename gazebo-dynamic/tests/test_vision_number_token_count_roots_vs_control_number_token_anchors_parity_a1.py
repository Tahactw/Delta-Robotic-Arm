"""Static parity contract (#3315): scripts/vision.py number-token
count/roots vs CONTROL.md vision number-token anchors.

Pins exact tokenize NUMBER tokens (classify in order hex 0x / oct 0o /
bin 0b / complex trailing j / float containing '.' or exponent e/E /
else int, underscores stripped for classification): total/distinct,
int/float split, hex/oct/bin/complex zeros, underscore-separated count,
singletons, top-10 tokens, positions/roots in source order, and
documented ``vision number-token`` anchors in CONTROL.md (exact empty set;
no ``number-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL = 225
EXPECTED_DISTINCT = 65
EXPECTED_INT = 151
EXPECTED_FLOAT = 74
EXPECTED_HEX = 0
EXPECTED_OCT = 0
EXPECTED_BIN = 0
EXPECTED_COMPLEX = 0
EXPECTED_UNDERSCORE = 0
EXPECTED_SINGLETONS = 45
EXPECTED_TOP10 = [('0', 45), ('2', 25), ('1', 22), ('255', 22), ('0.0', 11), ('1.0', 10), ('2.0', 7), ('3', 6), ('180.0', 4), ('60', 4)]
EXPECTED_POSITIONS = [(51, 21), (51, 27), (51, 32), (52, 13), (52, 18), (52, 23), (53, 10), (53, 31), (55, 13), (56, 14), (61, 20), (69, 16), (69, 19), (69, 23), (69, 29), (69, 32), (69, 37), (69, 46), (69, 51), (69, 55), (69, 61), (69, 66), (69, 71), (70, 16), (70, 20), (70, 24), (70, 30), (70, 34), (70, 39), (71, 16), (71, 20), (71, 24), (71, 30), (71, 35), (71, 40), (77, 13), (78, 13), (81, 13), (82, 13), (83, 15), (94, 21), (102, 25), (103, 30), (103, 45), (104, 32), (104, 47), (112, 18), (113, 18), (114, 29), (116, 21), (116, 29), (118, 19), (118, 32), (124, 16), (125, 23), (126, 23), (127, 15), (127, 32), (136, 43), (136, 59), (138, 21), (138, 30), (138, 48), (139, 61), (139, 69), (139, 77), (140, 46), (140, 70), (143, 41), (143, 56), (143, 71), (158, 52), (159, 40), (160, 22), (160, 37), (161, 22), (161, 37), (163, 16), (164, 31), (164, 63), (164, 68), (165, 41), (165, 66), (165, 71), (165, 76), (166, 18), (167, 60), (167, 65), (167, 70), (168, 31), (168, 64), (168, 69), (168, 74), (171, 40), (171, 45), (180, 35), (180, 49), (180, 54), (181, 35), (181, 49), (181, 54), (190, 41), (190, 56), (190, 72), (191, 34), (191, 49), (191, 61), (205, 41), (207, 41), (207, 46), (210, 26), (211, 26), (211, 31), (212, 24), (212, 36), (212, 45), (212, 60), (212, 72), (212, 81), (213, 16), (213, 53), (213, 58), (213, 63), (214, 24), (214, 31), (214, 34), (217, 11), (218, 15), (218, 20), (219, 17), (220, 44), (224, 27), (225, 54), (225, 57), (237, 52), (238, 43), (238, 50), (240, 47), (240, 54), (256, 40), (266, 14), (270, 27), (270, 35), (270, 43), (270, 58), (270, 66), (274, 24), (274, 39), (276, 19), (278, 63), (278, 66), (283, 22), (286, 29), (286, 40), (290, 33), (295, 22), (309, 23), (309, 28), (309, 56), (310, 22), (310, 27), (310, 52), (312, 24), (314, 24), (319, 57), (327, 46), (346, 35), (346, 47), (346, 64), (347, 28), (347, 44), (349, 23), (355, 33), (355, 49), (355, 63), (356, 43), (356, 64), (357, 37), (362, 21), (363, 59), (363, 64), (369, 33), (370, 45), (372, 55), (379, 23), (381, 19), (382, 21), (382, 33), (383, 18), (385, 20), (385, 33), (386, 20), (386, 33), (424, 39), (426, 46), (428, 44), (428, 54), (430, 55), (431, 47), (432, 45), (434, 48), (434, 53), (442, 45), (444, 37), (444, 50), (446, 28), (447, 37), (455, 58), (458, 52), (458, 58), (459, 28), (486, 48), (487, 39), (487, 45), (487, 63), (503, 55), (527, 29), (543, 41), (552, 15), (570, 28), (584, 22), (586, 52), (591, 23), (619, 50), (620, 43)]
EXPECTED_ROOTS = ['0.55', '0.0', '1.05', '640', '480', '1.15', '2', '2', '0.22', '0.040', '2', '0', '90', '60', '8', '255', '255', '168', '90', '60', '180', '255', '255', '38', '70', '50', '88', '255', '255', '95', '90', '50', '130', '255', '255', '0.022', '0.058', '1.7', '0.86', '0.80', '1.30', '0', '1.0', '2', '1.0', '2', '2', '2', '1.0', '2', '2', '0', '1', '2', '0', '1', '2', '2', '2.0', '180.0', '180.0', '2.0', '180.0', '90.0', '180.0', '90.0', '90', '0.0', '10', '60', '60', '0', '40.0', '30', '1', '20', '2', '0', '0', '255', '255', '180', '179', '255', '255', '179', '179', '255', '255', '0', '180', '255', '255', '255', '255', '0', '1', '1', '0', '0', '1', '0', '6.0', '3', '0.35', '0.92', '1.08', '255.0', '0.0', '1.0', '2', '0', '0', '2.0', '2.0', '2', '2.0', '2.0', '2', '1.0', '2.0', '0.0', '1.0', '255.0', '0', '255', '1', '2', '0', '1', '0', '0.0', '0', '255', '0', '0', '0.0', '0', '0.0', '2', '0', '0', '255', '1', '255', '2', '0.15', '200', '25', '3', '3', '80', '0', '0', '0', '6.0', '0.0', '1.0', '1.0', '0.0', '1.0', '1.0', '0.6', '0.4', '3', '1000.0', '0.8', '0.045', '0.40', '0.05', '0.9', '0', '0', '0', '0', '0', '0', '0', '0.0', '0.5', '0.14', '2', '1', '1', '3', '0', '0', '2', '1e-9', '0', '1', '0', '2', '0', '2', '1', '0', '2', '1', '1', '0', '1', '0.0', '1', '0', '1', '1', '2', '0.19', '0.16', '0.6', '0', '3', '0.02', '0.3', '0.03', '1000.0', '0.03', '0', '1', '0', '0', '1', '1', '0.95']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 225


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
    return re.findall(r"vision number-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"number-token", DOC.read_text(), flags=re.IGNORECASE))


def test_vision_number_total_exact():
    assert len(number_tokens()) == EXPECTED_TOTAL


def test_vision_number_distinct_exact():
    assert len(set(t.string for t in number_tokens())) == EXPECTED_DISTINCT


def test_vision_number_int_float_split_exact():
    assert (kind_count("int"), kind_count("float")) == (EXPECTED_INT, EXPECTED_FLOAT)


def test_vision_number_base_complex_zeros_exact():
    assert (kind_count("hex"), kind_count("oct"), kind_count("bin"),
            kind_count("complex")) == (EXPECTED_HEX, EXPECTED_OCT,
                                       EXPECTED_BIN, EXPECTED_COMPLEX)


def test_vision_number_underscore_exact():
    assert sum(1 for t in number_tokens() if "_" in t.string) == EXPECTED_UNDERSCORE


def test_vision_number_singletons_exact():
    counts = Counter(t.string for t in number_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_SINGLETONS


def test_vision_number_top10_exact():
    counts = Counter(t.string for t in number_tokens())
    top10 = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top10 == EXPECTED_TOP10


def test_vision_number_positions_exact():
    assert [t.start for t in number_tokens()] == EXPECTED_POSITIONS


def test_vision_number_roots_exact():
    assert [t.string for t in number_tokens()] == EXPECTED_ROOTS


def test_vision_doc_number_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(number_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
