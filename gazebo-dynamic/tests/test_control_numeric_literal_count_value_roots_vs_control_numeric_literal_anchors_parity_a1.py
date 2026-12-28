"""Static parity contract (#2980): scripts/control.py numeric-literal
count/value roots vs CONTROL.md control numeric-literal anchors.

Pins the exact numeric-literal count (AST Constant int/float/complex,
excluding bool), type roots, unique-value count, zero/one counts and
per-literal roots (position, type, value, sha256 of the AST dump) in
control.py, and the documented ``control numeric-literal`` anchor
occurrences in CONTROL.md (exact set as it stands), so the code/doc state is
pinned exactly. Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_NUMERIC_LITERAL_COUNT = 133
EXPECTED_TYPE_ROOTS = {'float': 79, 'int': 54}
EXPECTED_UNIQUE_VALUE_COUNT = 25
EXPECTED_ZERO_COUNT = 70
EXPECTED_ONE_COUNT = 17
EXPECTED_NUMERIC_LITERAL_ROOTS = [(41, 16, 'float', 1.4, '6884f882f71c6490ba661cdc175c03168cab82c3af085aba9f0d37c70669c40c'), (72, 19, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (72, 32, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (72, 45, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (74, 20, 'float', 1.0, 'a77ce679a39d58612d22d1de65d61b51b39b980ebe20eded1309aa6215eb9387'), (74, 39, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (74, 47, 'float', 1.0, 'a77ce679a39d58612d22d1de65d61b51b39b980ebe20eded1309aa6215eb9387'), (78, 16, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (80, 28, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (81, 58, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (86, 38, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (86, 59, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (87, 39, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (88, 68, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (102, 17, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (103, 29, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (103, 46, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (104, 11, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (105, 32, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (109, 16, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (109, 40, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (112, 16, 'float', 3.0, '022c56809209a4ff9fbb0c9f001593ceb31714dc930e8eb022fb186f5b2eb797'), (113, 16, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (113, 33, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (114, 41, 'float', 4.0, '68915af41588bea895b9909192f00a7ba5271fceae1cfe7ab98621bc2313a02d'), (114, 53, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (115, 36, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (115, 42, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (118, 21, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (118, 35, 'float', 1.0, 'a77ce679a39d58612d22d1de65d61b51b39b980ebe20eded1309aa6215eb9387'), (118, 41, 'float', 3.0, '022c56809209a4ff9fbb0c9f001593ceb31714dc930e8eb022fb186f5b2eb797'), (118, 47, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (118, 52, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (121, 36, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (122, 20, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (122, 25, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (122, 30, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (122, 35, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (124, 35, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (124, 40, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (124, 45, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (125, 20, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (129, 28, 'float', 0.5, '58547221ee78862df0bb04b94411232b1c0ac1918af7004d5c66795b18b1b8b8'), (129, 46, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (129, 65, 'int', 3, '9084d9e7883c1863a636c76e7bbb39dcab454c4a629ddb9b02e896f4c3ea1c29'), (129, 69, 'float', 6.0, '05b8ad339252c736db95f78329a25b016ef8693cfc700749c3e75d1a608bf2f3'), (130, 28, 'float', 0.5, '58547221ee78862df0bb04b94411232b1c0ac1918af7004d5c66795b18b1b8b8'), (130, 49, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (133, 28, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (136, 31, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (136, 36, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (136, 41, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (148, 15, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (150, 15, 'float', 0.35, '3c8f2c4ad5ad41f6e8999bbb28d7bc8a7c36e615a6d10940c376ac9d6219d778'), (150, 21, 'float', 1.875, '78247532ae0886468c48992462dc6e753a1bee8e6c4bc8ee9dcb55b511e068a6'), (166, 38, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (166, 46, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (166, 51, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (166, 56, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (188, 28, 'float', 0.112, 'b215cc2497e73b8467c8d9fccb3114b814d51cbdd607333f3c23d70578c24ea3'), (189, 27, 'float', 0.06495, '8558fa670e2de757f3c9ecf7fbba000138e257e76bf38e6991c4fb7c8c088ba5'), (190, 31, 'float', 0.0008, '77f5e6916e02e62cb74fca92ce201f7f0f27c39dbc99f7d54c04db176a8226b9'), (191, 22, 'float', 0.019, '2dfbd86a16903554f956dec0c34b5a3cda7fb3c3cc08bb92f7565fc6ba9845a8'), (192, 27, 'float', 0.055, '23a35f130324081a0d014e14225b3cf253431fc17d4ddd3ca52136e895ace51e'), (193, 26, 'float', 0.05, 'e0ac13a13b32646f13407c13895922285064a254ec1b55656311d5f844e2bbf5'), (194, 21, 'float', 0.1299, '10cb1c0cceb82329d92c5d17ae7fa791d9000cf1b6800c1f3a4ec28de075f3e4'), (195, 21, 'float', 9.81, 'b5b626baa50457c2bfab6d6e22f453fadb814c83d75e1d3f58efe0f4810b36b0'), (209, 15, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (209, 71, 'float', 3.0, '022c56809209a4ff9fbb0c9f001593ceb31714dc930e8eb022fb186f5b2eb797'), (211, 55, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (212, 41, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (235, 34, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (240, 23, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (242, 24, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (243, 30, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (244, 26, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (251, 17, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (261, 44, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (268, 37, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (268, 44, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (285, 27, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (287, 26, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (293, 19, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (294, 30, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (295, 21, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (296, 31, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (297, 58, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (316, 24, 'float', 0.004, '9242d5553db9eb9f2855f18b9f88dfb3fc659697646d798c857910d567d4bb30'), (317, 44, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (317, 72, 'int', 2, '72263497eca1fae09934eb2a5fd87010ab1c1319f8a419e68001ccc729cc14da'), (318, 25, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (320, 22, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (320, 58, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (322, 31, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (323, 35, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (326, 32, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (327, 39, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (329, 52, 'float', 2.0, '447490a807e628a6162661e4da0ccdff0096c92a89ac43ab9a50e7bc7f47f311'), (330, 65, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (331, 50, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (332, 44, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (332, 57, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (333, 44, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (333, 57, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (342, 19, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (366, 27, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (366, 43, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (366, 64, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (368, 32, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (370, 38, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (405, 29, 'float', 0.03, 'd54e56d91e41903e6cc8ade9047498ac80760e03aec5736e7e1bddd1dd69a470'), (405, 52, 'float', 8.0, 'ce9ef4a87ada7497fec24546b0e1a28901904ee90e5e4ff7b6ea3813d5eea2ae'), (405, 70, 'float', 0.001, 'e19a5d6413f9e1eb80dc797ae5134cc7aaf0c25fedd127b6b4c5d493c95a1178'), (406, 34, 'float', 0.0005, '80bba498d78e9eda6dd757c923ffb02521d7ab3aa044ac0a1c3f92eaf5a89803'), (406, 50, 'float', 0.01, '8530690a006323b2d55a0633fe64f6581a15bcdf80eee5733c6547397e763ef2'), (415, 24, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (415, 48, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (415, 69, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (416, 39, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (416, 59, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (421, 18, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (432, 26, 'int', 3, '9084d9e7883c1863a636c76e7bbb39dcab454c4a629ddb9b02e896f4c3ea1c29'), (441, 18, 'float', 0.0, '624c0d6fb9bc114c7cf70e82e568f5bd336b8001b9eae8728e4668efe50542a3'), (448, 16, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (459, 44, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (459, 47, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (459, 63, 'float', 1e-12, 'fbb85e24c0dbadf8c97b393398a3c2ff0a47b821dcfd3711e89fdda9e3994925'), (460, 38, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (460, 41, 'int', 1, 'dcce64221460ae02ade35eabf689c8afe44d59a36c7cf9a2a9db244a4284ded2'), (466, 17, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (468, 16, 'float', 1.0, 'a77ce679a39d58612d22d1de65d61b51b39b980ebe20eded1309aa6215eb9387'), (468, 37, 'int', 0, '3665a31e7cefc7e4d62b864a2de16f8ac2d46f669e7695b79bdeb398cebfcfae'), (468, 44, 'float', 1.0, 'a77ce679a39d58612d22d1de65d61b51b39b980ebe20eded1309aa6215eb9387')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_NUMERIC_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 133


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
    return re.findall(r"control numeric-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_numeric_literal_occurrences():
    return len(re.findall(r"numeric-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_numeric_literal_count_exact():
    assert len(numeric_literal_roots()) == \
        EXPECTED_NUMERIC_LITERAL_COUNT


def test_control_numeric_literal_type_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[2] for r in numeric_literal_roots()).items())}
    assert roots == EXPECTED_TYPE_ROOTS


def test_control_numeric_literal_unique_value_count_exact():
    assert len({r[3] for r in numeric_literal_roots()}) == \
        EXPECTED_UNIQUE_VALUE_COUNT


def test_control_numeric_literal_zero_count_exact():
    assert sum(1 for r in numeric_literal_roots()
               if r[3] == 0) == EXPECTED_ZERO_COUNT


def test_control_numeric_literal_one_count_exact():
    assert sum(1 for r in numeric_literal_roots()
               if r[3] == 1) == EXPECTED_ONE_COUNT


def test_control_numeric_literal_roots_exact():
    assert numeric_literal_roots() == EXPECTED_NUMERIC_LITERAL_ROOTS


def test_control_doc_numeric_literal_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_numeric_literal_occurrences_exact():
    assert doc_numeric_literal_occurrences() == \
        EXPECTED_DOC_NUMERIC_LITERAL_OCCURRENCES


def test_control_numeric_literal_parity_gap_pinned():
    assert len(numeric_literal_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
