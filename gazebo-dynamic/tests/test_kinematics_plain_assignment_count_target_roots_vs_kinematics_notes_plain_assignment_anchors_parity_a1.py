"""Static parity contract (#2951): scripts/kinematics.py plain-assignment
count/target roots vs KINEMATICS_NOTES.md kinematics plain-assignment anchors.

Pins the exact AST Assign count, target roots, value roots, target-count
roots and per-assignment roots (position, target types, value type,
target count, sha256 of the AST dump) in kinematics.py, and the documented
``kinematics plain-assignment`` anchor occurrences in KINEMATICS_NOTES.md (exact set as
it stands), so the code/doc state is pinned exactly. Stdlib only; parsed
as AST/text, the target script is never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_PLAIN_ASSIGNMENT_COUNT = 29
EXPECTED_TARGET_ROOTS = {'Name': 25, 'Tuple': 4}
EXPECTED_VALUE_ROOTS = {'BinOp': 10, 'Call': 11, 'Constant': 1, 'List': 3, 'Name': 1, 'Tuple': 2, 'UnaryOp': 1}
EXPECTED_TARGET_COUNT_ROOTS = {'1': 29}
EXPECTED_PLAIN_ASSIGNMENT_ROOTS = [(2, 0, ('Tuple',), 'Tuple', 1, '628c8ad23f771354e39b34aa21a2e97e5e6ca7d869b64512b20aa7d26e86b9d4'), (3, 0, ('Name',), 'Constant', 1, '1326f7e2fbd534b4fb848c70d9f957d7550bf18c161cc5fe56e950d8d285b603'), (4, 0, ('Name',), 'Call', 1, '0d471b701c724d3ad7d545f0313e8ddfd6ef3c85de9886e7b5a01247cc8b33fe'), (11, 4, ('Name',), 'Call', 1, 'fa7e1aa377a0b620cae6920d597484b06d9a49b3c5749abf689d10c9c6f57cf9'), (14, 4, ('Name',), 'List', 1, '33799a538a88901f888ca8773d905dfa0dba8eed9c2016cab5b7d36fd38991ab'), (14, 11, ('Name',), 'List', 1, '5e055cca339ae00992d93bfc8b7383c268df678a9dbcbee9d09b3b723ca31f6e'), (16, 8, ('Name',), 'Call', 1, '447d0d06d9e21aeec24fd21dc998a7ee6e43b0206e65529b459c65eee79639ed'), (17, 8, ('Name',), 'BinOp', 1, 'e7868082768f78ebb839dc746c78d7afff3fb95d06f07fe10d57f03dc08ff34f'), (18, 8, ('Name',), 'BinOp', 1, '61050632ac7580abd358d400f53496ae077254cc4ec5aa6f39e563d222f98dc0'), (19, 8, ('Name',), 'BinOp', 1, '55280ea27c66677c405e03bd27c54e368f8393b375cd836e2d4d1983a6c1024f'), (22, 8, ('Tuple',), 'Tuple', 1, 'af57299b25fa73a6410b6eb2f182f08fb8431108d53859af8660478190339ad1'), (23, 8, ('Name',), 'Call', 1, '42d5e14bf323eb18e6c0d628c44342069de49c68ee6f461584736c52976abb66'), (24, 8, ('Name',), 'BinOp', 1, '3a2c0236e573e7ca94e3cf03796fcdff1076902e544d158f21551c74fb8d983a'), (28, 8, ('Name',), 'Call', 1, '976af83984c3879c31eeff13e2429dd3e78945f09b58a4387459b8cfd0ec1013'), (29, 8, ('Name',), 'BinOp', 1, '006c3c43c8a13fbaeec97bf506435337721e67e17e4183f57e52fe1688e3c2cd'), (30, 8, ('Name',), 'BinOp', 1, '06d1fdfa8d48b9a67603e30fd44d7870bc2956714868dfa02640cc3e70aeaf2b'), (32, 8, ('Name',), 'BinOp', 1, 'f03d34affd597a0dcee2c27a725f62ac0262bbd9f05c5cb78eefff25c8be71cf'), (34, 8, ('Name',), 'Call', 1, '907361b33131cc148611e63ff4107c035dd3bee9a265fa7f01c7593c315c710c'), (35, 8, ('Name',), 'Call', 1, 'f355ca7638ba8460618b79201887fbc42bd4f4075d144f2faa7a7764c41e630f'), (37, 8, ('Name',), 'BinOp', 1, 'b43f696917a27184f147953baab52641d25583478e9d6c4bdf10a9c708c88ada'), (38, 8, ('Name',), 'BinOp', 1, 'def2ac152dca460afd3ca1c89d9add718ab4f230881d417d106bbfbfe125811f'), (39, 8, ('Name',), 'List', 1, 'a8ec99aae32030d97c3792be95f9a831e9c80bd9c8cc13fab12c1995e97c000e'), (40, 8, ('Name',), 'Call', 1, '885a51189742b2aa388a2ad831e4789066b1ffdec0f8252e2d61e6a2d0ae943b'), (41, 8, ('Tuple',), 'Name', 1, 'f12f47e86ee7f70effdfc67baf31ed7113de95046e314dcc9bc00009aa83325c'), (41, 21, ('Name',), 'UnaryOp', 1, '8cf2e1f6bead4dea86ca096546fb1faa5d03eb57ba66e70730b21c9a640ebc4e'), (44, 4, ('Name',), 'Call', 1, 'd9765d1ec004cf0213f324b6864b832bf3289663d8bf10ca716394ada1efaa16'), (49, 8, ('Tuple',), 'Call', 1, '25a0b6cd0d29c0c19e1dfa2b1e123ad0a31418b6cecf0f255885744549fbbf24'), (51, 12, ('Name',), 'Call', 1, '7221b09839c884545cde101266b77d939b27d7a871447f9e82575a0d03a90998'), (51, 53, ('Name',), 'BinOp', 1, 'd9befc7ba0536184fe327fc6eebbceaab481dfed5ca0e9ca9beb99269c046cee')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PLAIN_ASSIGNMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 29


def plain_assignment_roots():
    tree = ast.parse(SCRIPT.read_text())
    roots = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            roots.append((node.lineno, node.col_offset,
                          tuple(type(t).__name__ for t in node.targets),
                          type(node.value).__name__, len(node.targets),
                          hashlib.sha256(
                              ast.dump(node).encode()).hexdigest()))
    return sorted(roots)


def doc_anchors():
    return re.findall(r"kinematics plain-assignment", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_plain_assignment_occurrences():
    return len(re.findall(r"plain-assignment", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_plain_assignment_count_exact():
    assert len(plain_assignment_roots()) == \
        EXPECTED_PLAIN_ASSIGNMENT_COUNT


def test_kinematics_plain_assignment_target_roots_exact():
    roots = {k: v for k, v in sorted(Counter(
        t for r in plain_assignment_roots() for t in r[2]).items())}
    assert roots == EXPECTED_TARGET_ROOTS


def test_kinematics_plain_assignment_value_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[3] for r in plain_assignment_roots()).items())}
    assert roots == EXPECTED_VALUE_ROOTS


def test_kinematics_plain_assignment_target_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[4] for r in plain_assignment_roots()).items())}
    assert roots == EXPECTED_TARGET_COUNT_ROOTS


def test_kinematics_plain_assignment_roots_exact():
    assert plain_assignment_roots() == EXPECTED_PLAIN_ASSIGNMENT_ROOTS


def test_kinematics_doc_plain_assignment_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_plain_assignment_occurrences_exact():
    assert doc_plain_assignment_occurrences() == \
        EXPECTED_DOC_PLAIN_ASSIGNMENT_OCCURRENCES


def test_kinematics_plain_assignment_parity_gap_pinned():
    assert len(plain_assignment_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
