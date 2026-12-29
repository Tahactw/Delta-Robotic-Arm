"""Static parity contract (#2981): scripts/kinematics.py numeric-literal
count/value roots vs KINEMATICS_NOTES.md kinematics numeric-literal anchors.

Pins the exact numeric-literal count (AST Constant int/float/complex,
excluding bool), type roots, unique-value count, zero/one counts and
per-literal roots (position, type, value, sha256 of the AST dump) in
kinematics.py, and the documented ``kinematics numeric-literal`` anchor
occurrences in KINEMATICS_NOTES.md (exact set as it stands), so the code/doc state is
pinned exactly. Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_NUMERIC_LITERAL_COUNT = 47
EXPECTED_TYPE_ROOTS = {'float': 22, 'int': 25}
EXPECTED_UNIQUE_VALUE_COUNT = 19
EXPECTED_ZERO_COUNT = 15
EXPECTED_ONE_COUNT = 1
EXPECTED_NUMERIC_LITERAL_ROOTS = [(2, 17, 'float', 0.07465, 'b0d6203c38ef58ee156e969d9ed7d9ca8cc7aa068b26763dd4c0a9c093a0b88e'), (2, 26, 'float', 0.0347, '33b489cc280b711f0739006f9a7b5d36e3a34c316b4b2b83da6dbc74ed10a936'), (2, 34, 'float', 0.1299, '10cb1c0cceb82329d92c5d17ae7fa791d9000cf1b6800c1f3a4ec28de075f3e4'), (2, 42, 'float', 0.3157, 'e8e685940785e3a90d811ce74179c0fe78c97e0dc3dbf533dcda318e89e4575d'), (3, 5, 'float', 0.62, '16762bdc912bc7e184e6740f46f5494c7e4c1d8f75a9e8efedf035e3692bd668'), (4, 19, 'float', 90.0, '4dea70917bb0bc08ae47cf14d111fec689d39274c8757fb3361c49286bcae85c'), (4, 24, 'float', 210.0, 'c9457c9e908964fea92cfd01ae29bdfefc917e9121140f64cace2661a3f8581f'), (4, 30, 'float', 330.0, 'e6b64fb7274967d527da9c1b0b042f084d92a5b247a39e4c087845f011ac2f3b'), (12, 19, 'int', 3, '9084d9e7883c1863a636c76e7bbb39dcab454c4a629ddb9b02e896f4c3ea1c29'), (16, 48, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (17, 29, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (17, 31, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (22, 24, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (23, 49, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (28, 30, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (28, 38, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (28, 41, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (29, 17, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (29, 25, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (29, 33, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (29, 42, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (29, 48, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (30, 17, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (30, 25, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (31, 16, 'float', 1e-12, 'fbb85e24c0dbadf8c97b393398a3c2ff0a47b821dcfd3711e89fdda9e3994925'), (32, 21, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (33, 17, 'float', 1e-12, 'fbb85e24c0dbadf8c97b393398a3c2ff0a47b821dcfd3711e89fdda9e3994925'), (34, 21, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (40, 39, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (43, 48, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (43, 50, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (43, 52, 'float', 1.0, 'a77ce679a39d58612d22d1de65d61b51b39b980ebe20eded1309aa6215eb9387'), (48, 15, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (48, 17, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (48, 19, 'float', 0.32, '61f718fc875034a1874b6eb6d2d6b0499d8a4924a94e1ba981c3b090a01759ed'), (48, 26, 'float', 0.08, '0099b46e604150e02efbf0ddf39f467d9c753cc0b24f427010a4328a87d4dbf7'), (48, 31, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (48, 33, 'float', 0.28, 'b26d5503845d689d974b1c9dcf2ecc55f324394e82e5222ffec49c5fe035fa4e'), (48, 41, 'float', 0.08, '0099b46e604150e02efbf0ddf39f467d9c753cc0b24f427010a4328a87d4dbf7'), (48, 46, 'float', 0.05, 'e0ac13a13b32646f13407c13895922285064a254ec1b55656311d5f844e2bbf5'), (48, 51, 'float', 0.25, '60f402c9c5241ce9e251543988a07bec2c6c220275c89680b909b0ad7fa309cf'), (48, 58, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (48, 60, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (48, 62, 'float', 0.25, '60f402c9c5241ce9e251543988a07bec2c6c220275c89680b909b0ad7fa309cf'), (49, 48, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (51, 48, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (52, 50, 'int', 5, '8101619acb0f71cdf7a87cfcaca8b765c70d61af7046dbd00a25efd2bcaeac4b')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_NUMERIC_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 47


def numeric_literal_roots():
    tree = ast.parse(SCRIPT.read_text())
    roots = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and \
                isinstance(node.value, (int, float, complex)) and \
                not isinstance(node.value, bool):
            roots.append((node.lineno, node.col_offset,
                          type(node.value).__name__, node.value,
                          hashlib.sha256(
                              ast.dump(node).encode()).hexdigest()))
    return sorted(roots)


def doc_anchors():
    return re.findall(r"kinematics numeric-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_numeric_literal_occurrences():
    return len(re.findall(r"numeric-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_numeric_literal_count_exact():
    assert len(numeric_literal_roots()) == \
        EXPECTED_NUMERIC_LITERAL_COUNT


def test_kinematics_numeric_literal_type_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[2] for r in numeric_literal_roots()).items())}
    assert roots == EXPECTED_TYPE_ROOTS


def test_kinematics_numeric_literal_unique_value_count_exact():
    assert len({r[3] for r in numeric_literal_roots()}) == \
        EXPECTED_UNIQUE_VALUE_COUNT


def test_kinematics_numeric_literal_zero_count_exact():
    assert sum(1 for r in numeric_literal_roots()
               if r[3] == 0) == EXPECTED_ZERO_COUNT


def test_kinematics_numeric_literal_one_count_exact():
    assert sum(1 for r in numeric_literal_roots()
               if r[3] == 1) == EXPECTED_ONE_COUNT


def test_kinematics_numeric_literal_roots_exact():
    assert numeric_literal_roots() == EXPECTED_NUMERIC_LITERAL_ROOTS


def test_kinematics_doc_numeric_literal_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_numeric_literal_occurrences_exact():
    assert doc_numeric_literal_occurrences() == \
        EXPECTED_DOC_NUMERIC_LITERAL_OCCURRENCES


def test_kinematics_numeric_literal_parity_gap_pinned():
    assert len(numeric_literal_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
