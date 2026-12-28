"""Static parity contract (#2950): scripts/control.py plain-assignment
count/target roots vs CONTROL.md control plain-assignment anchors.

Pins the exact AST Assign count, target roots, value roots, target-count
roots and per-assignment roots (position, target types, value type,
target count, sha256 of the AST dump) in control.py, and the documented
``control plain-assignment`` anchor occurrences in CONTROL.md (exact set as
it stands), so the code/doc state is pinned exactly. Stdlib only; parsed
as AST/text, the target script is never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_PLAIN_ASSIGNMENT_COUNT = 112
EXPECTED_TARGET_ROOTS = {'Attribute': 48, 'Name': 59, 'Subscript': 3, 'Tuple': 5}
EXPECTED_VALUE_ROOTS = {'Attribute': 3, 'BinOp': 20, 'Call': 45, 'Compare': 1, 'Constant': 14, 'Dict': 1, 'IfExp': 7, 'List': 9, 'ListComp': 4, 'Name': 3, 'Subscript': 2, 'Tuple': 2, 'UnaryOp': 1}
EXPECTED_TARGET_COUNT_ROOTS = {'1': 110, '2': 1, '3': 1}
EXPECTED_PLAIN_ASSIGNMENT_ROOTS = [(41, 0, ('Name',), 'Constant', 1, '98883f6a9c3f01b98854fbe0569a0464e06035a5a9368309d0423f8083f33c93'), (74, 8, ('Attribute',), 'IfExp', 1, '6103570fdc1ac5414b725b729746d0d7dd7fc0ac7cdba54b516fe5b273ef4510'), (75, 8, ('Name',), 'Call', 1, '7c6858c4dc4d3dd4317300138ba3324860379b0bfd546330d34eb0d36a246921'), (76, 8, ('Attribute',), 'Call', 1, 'f1552f8982cd84f4f5800e7026579115767e67566e469245c65db65299a9a33d'), (77, 8, ('Tuple',), 'Tuple', 1, '477bd7b50bdad947dae0b973fa70f2e7083a3d7b4dd3686b0076c14de9221920'), (79, 12, ('Attribute',), 'List', 1, '781b8c2f64c95bf959a208b9cd7679c96df4624cdb6fbf9c8301c2f7cada4699'), (80, 12, ('Attribute',), 'Constant', 1, '2e19507df2304923f5713db899f6ea31f55325e66984fa6c41c11ad09c56c7cb'), (81, 12, ('Attribute', 'Attribute'), 'Constant', 2, '8f56add0823c8501ea7a90236cd4a00b9e60b0fba288099e1196538e2c892a24'), (83, 8, ('Tuple',), 'Call', 1, '28652bb21aa4f10c38a539b3d365b90f0068b003174b131e0e0ce042456c0113'), (84, 8, ('Name',), 'Attribute', 1, '00d8a9b6bd0259552b09ce92cd5dca5a76ebc76c892d1bdfff706229b4b5fc98'), (86, 8, ('Attribute',), 'List', 1, 'f14770387bfd177fc47610beaf62a97c56b99fd64f7c6bb9b6bc83ed5f135f8a'), (88, 8, ('Attribute',), 'ListComp', 1, 'f1adc3d939fa7d56aeade3d0fd4099e36e4ded19aeeb460f95dd1f868c52eaa8'), (89, 8, ('Attribute',), 'Call', 1, 'c830ecf33ae71391086e89704e54a2849f09c695ac595e234b24d72d7294ea70'), (90, 8, ('Attribute',), 'BinOp', 1, 'fa93716b1849f22194d6a3da286bbd1ef2e3996f7d74d0534cfd8562493c8b82'), (91, 8, ('Attribute',), 'BinOp', 1, 'c3121e7b9557e724163c0fa1a7b759ac1fa7fca61ef3351ffd3db7a88917f2f9'), (95, 8, ('Tuple',), 'Tuple', 1, 'baf2ffee4ac8ccae69ea2d2dd81721b7ef54907123127c01b39985a05293d013'), (98, 12, ('Name',), 'BinOp', 1, '3938ac10d5258df342f3c1a844a8730b6a0c31fab925b62cd57b804e17c723a4'), (99, 12, ('Name',), 'BinOp', 1, 'd8e71ff36b9142208c4f1341f7f0ad20f60fcdeba357741f0efd709dcff933c5'), (101, 12, ('Name',), 'Call', 1, 'a4c52dd3664eeae1b4baa5639fb01e369afc141c48184190622e3c228b98a082'), (102, 12, ('Name',), 'Constant', 1, '600f6ad4d9edfd9c891397fecb0300e1b118cd11ffab326e5f8b55219f6ef2dd'), (103, 8, ('Name',), 'BinOp', 1, '7f496f7eefcf756086a89cb09d9960a142cc7749655c8458353aebff97b6afe1'), (108, 8, ('Name',), 'BinOp', 1, '6734a0940f77134aabb036d43ce436556a62b126ff46b4cf43a46a72609b8b27'), (112, 12, ('Name',), 'BinOp', 1, '74e2efe2276825b75e75f1db8194278efea1bb1bbcb2b80c7baa6261d8030ddf'), (113, 12, ('Name',), 'BinOp', 1, '60221057746d7bc0a946a3061939ba03fa90056467b4d4ad927b8148277428ed'), (114, 12, ('Name',), 'BinOp', 1, '65a811e5d024d581713aeb49932e78b205a39a38c2dfe49e6624e0ae4585c9fb'), (125, 8, ('Name', 'Name', 'Name'), 'Constant', 3, 'baba23111d5dedc7f52408bb5aff2b3e3f0d361e1a92ce84e487cfb87927d45e'), (126, 8, ('Name',), 'Call', 1, '814b5a69ff7fb5ea23e2eabb95619b3a6ca93054299be3c5bb946bcce70905b6'), (128, 12, ('Name',), 'Call', 1, 'ad4d3154be9fc1e73e786674a099b91b7cbc58fc179b64a9afae7e35d29d7c71'), (161, 8, ('Attribute',), 'Call', 1, '6d44fa7dcab5aeb9a43a8b3b685ee48b956426259f2c170712529a876f873b7b'), (162, 8, ('Attribute',), 'Call', 1, 'd8630848e75665253814dad70074d64b668a4387e7d074b6a47dbb11e6a19c7a'), (163, 8, ('Name',), 'Call', 1, 'a70f0d644a6007e13b6b32a34e38f216af5752c3f6005206ffb51b9b8600d491'), (164, 8, ('Attribute',), 'Call', 1, '0d03c6f12386a9e6acd261f2e4bd425e7fec32b1a58a4dfdc2aca499bd1ab7cb'), (165, 8, ('Attribute',), 'IfExp', 1, '81b8ab6ad172387ce099125677d2df9adf354782e2cf26110a64ad97bfbcde29'), (167, 8, ('Attribute',), 'Call', 1, '59b3d9c9b90eb9fac61a337f188ffc9ab49aeaf4ddbe20d89aa2c00958f2cae4'), (168, 8, ('Attribute',), 'Attribute', 1, '6ec56c0c7af67285cc72825534bd56e4c95f29991f13464976234f112eb469fc'), (171, 8, ('Tuple',), 'Call', 1, 'ec3922552d0472b4bfbaf84e7df14400b5b8c0fdda46e8d5fca781b8a3b01fc0'), (172, 8, ('Name',), 'Call', 1, '74e51150b2d3f116084a3e292af38786858194e5734988b06b7b6e4e3fc4b509'), (173, 8, ('Name',), 'Call', 1, '10172f218ff79ff6c9e7840585a86d4299fc0b0f7a584c3a645acb56fec65b95'), (174, 8, ('Name',), 'Call', 1, '82995ca712b8b7963ccd450661a853c675c493a4356bc483b9327750e01bba4a'), (208, 4, ('Name',), 'Name', 1, 'bf05d2767e31f8d6a7fdc5670eb82add2dbcded359edfd185cb8239df618aaaf'), (209, 4, ('Name',), 'BinOp', 1, '818fe13b2d8af2d7144d3c2a9a00b592846513ca1e7904ff3c63a3d0a131a37b'), (210, 4, ('Name',), 'BinOp', 1, 'f19471bc3b61ad61fcabfb4a2e9602e2072760cd5163870d3fde35cc6bfa0fe0'), (213, 4, ('Name',), 'List', 1, 'f2332556c8b0f939f8df14dcc3c2fbd744251fc9a9099c046b7e2b38f8d8357a'), (215, 8, ('Name',), 'Call', 1, '4048e0077ca34f9078f9eea436bec13443fb2780cce1e98e4f6ce8f1d87af7c3'), (216, 8, ('Name',), 'Call', 1, 'e8976059875c435d1656546b730af0d172323714fd02fd78ed766b0912d6764a'), (217, 8, ('Name',), 'BinOp', 1, '3f19a23af36f4138abc3059d20b4f52b77e14e3505e9f23ee8212617fe45cd2f'), (236, 8, ('Attribute',), 'Call', 1, '5317f13327af6f84a1dc87db24b2d327365f52bbea2a8addb873d983a2c26a51'), (237, 8, ('Attribute',), 'Call', 1, 'c658eae2dddeea9e8eb4abf0f0d20306c4585fede1b190d1f8b20e985723c85e'), (238, 8, ('Attribute',), 'Call', 1, 'ee5bd79caf3d3d21d321b7071bf6ad5d9c0df7e0ace6f63fdaf453ff97ce1c6f'), (239, 8, ('Attribute',), 'Call', 1, '17d9b2d7489e68a0c24643b94bd6eb3c63e07739de31dbefcad3c81e2df45eff'), (242, 8, ('Attribute',), 'Constant', 1, '2d76995663e5fd75b67db9f19f3a8ab57f39975995282d0b9f0308ef345f329b'), (243, 8, ('Attribute',), 'Constant', 1, 'dda2ad902e3c5c99291e02a1290325af68ccec6be25801d7e443f695df1a7e2d'), (244, 8, ('Attribute',), 'Constant', 1, '962f608aff06c75bddcefbb89af6ca1c99d576288624ef0e812cb2499886ca67'), (247, 8, ('Name',), 'Call', 1, '59a986e681ea85ebfcd92387ac1c1e2589cd89c1cfe651722adc2853aa262bf0'), (248, 8, ('Name',), 'Call', 1, 'b17b71ee574ef5d78c9f045224597724ffba4fd3641d40c288aab7c02636d775'), (249, 8, ('Name',), 'Call', 1, 'c6f8788ed4d0fade9bd9a1d5214be774133b67cda3e1fb7a5fff0d4a107c630e'), (250, 8, ('Name',), 'Call', 1, 'c620b4442d758fba689cf7eee99629357173e2a98ac830ec5a83ea78f94dd9fb'), (253, 8, ('Name',), 'BinOp', 1, '29734eb6259bb04f879c62d38a2b76e9f3d7829586b649f616bc82dc3616ab2a'), (255, 8, ('Name',), 'Call', 1, 'b4c867319f49c2d37317ba9ff96c06a0c8ec9227787f53e96e304cfeac757234'), (256, 8, ('Name',), 'Compare', 1, 'f4e8663404fc2f9f93eae77256134745d7fef3a1ffccb5bc5d985bc5348193a9'), (284, 8, ('Attribute',), 'Call', 1, '494d1c24acb979720f732941655f9bf2c8de8e1603a8befc4ff9e5aac1f8eceb'), (287, 8, ('Attribute',), 'Constant', 1, 'd1bace5ee29714ce4f083e1b1b5ef8c02b510df18875dfb413a13ff9264ba33b'), (290, 8, ('Name',), 'Call', 1, '14d452276a954fad02983a8e97911489c78838522b69a71359926c6b33bf28e3'), (291, 8, ('Name',), 'Call', 1, '18feb34bc3e58af4e797eeeffef25f6a7051b670d000355f0b7ed9dfff7e9ee8'), (292, 8, ('Name',), 'BinOp', 1, '5725b918bd9045a71efdefc29c0eb68eaec8e791b102be748197fa798f5d0edd'), (294, 12, ('Attribute',), 'Constant', 1, '488fd0cbaa350629e406fe083b07a0992699cba0f951b6b7837ecc4759fea00f'), (296, 12, ('Attribute',), 'UnaryOp', 1, '2542ee98085d6b4c34c0f99b1d3f1d2c4bf32d399e1feae4f2683d57bc3bfead'), (317, 8, ('Name',), 'ListComp', 1, 'b377f8f7022b4b8aa8b63bdc8023c9bd3ed5119350df75846e2a5837a33b62ed'), (320, 8, ('Name',), 'ListComp', 1, 'a68f08ee36fcb3f4836b508d794bf45c3eba735f5be2e7d78770dc5d36c51acc'), (321, 8, ('Attribute',), 'List', 1, '4fe1d9b416d276df294f782f3ab76279be1e86537390b8272de865cf1c965023'), (324, 16, ('Name',), 'List', 1, '84b61c0378b69b4c0e9ce2b16f9cb0dfeda28f17b12d9c68aa80b40911b2295c'), (334, 8, ('Attribute',), 'Call', 1, '63ff9869e5b6de317e79b04b9b9f63f8ee2821d5a270b28d8d94247b9173003c'), (335, 8, ('Attribute',), 'Call', 1, '923c87ddad255c810c8be61a2e97e2d431dd79bdad1f8b9e7cc8e7804a92696d'), (344, 8, ('Tuple',), 'Subscript', 1, 'e11000e468b6b4d9a8282109de0aff3501084d5c0cbcea80d55934fa89db77ef'), (345, 8, ('Name',), 'BinOp', 1, '777d71c1870d717a74c2388c28a96ff5968e51790ca8e9641eed4afcee099b8a'), (363, 8, ('Name',), 'Dict', 1, '575ea1d7cc2316ec3fb41460455e6a957b240c8f32558090c456fb6852c7315f'), (365, 12, ('Name',), 'Call', 1, '9331f842d2c09d4b233c76d67c38c1b9b69bca40f0a6973054168ba72bc145bc'), (371, 12, ('Subscript',), 'Call', 1, '8fa4fc5338f93bdc2cadc5bcb2c08405ae06ef4f39b9ca92b41a7710e6cfd91f'), (376, 20, ('Subscript',), 'IfExp', 1, '224da03a860720b12dfb4ef28a0678b2b127460fbfd7f3f163da9d33b08e4eb6'), (379, 12, ('Subscript',), 'BinOp', 1, 'eea51d5fd10c1b19be0b813cc8e05d042f3fec5c48712824ceac469ca7cbf8c0'), (408, 8, ('Attribute',), 'Call', 1, '70a1ecb5b8806159c2c4e774db431a92d10d0a5acd92e7743c42763a14269b96'), (409, 8, ('Attribute',), 'Call', 1, '3919271369db46112fb94aa5f33a0c794c987e86a3c17f827f64b9cb592e7ab1'), (411, 8, ('Attribute',), 'Call', 1, 'b4870254221de6bd9ed232ccb609d855411d4f73f45063dcab8947515ab8b8e6'), (412, 8, ('Attribute',), 'Call', 1, '1f4f35a6a27cc2d965f2a86bd57f1ffb99086ff44a514faf83dcf33928051f57'), (414, 8, ('Attribute',), 'Call', 1, '999a1264f34e95a5025fe7753f117041aac23c9fbc9d8cb15da0b5c18bbf4543'), (419, 8, ('Attribute',), 'Constant', 1, '31e6d78bc1beaaffd8493bad2426263b55330fd58a7e286c0cfd62829d84bb76'), (420, 8, ('Attribute',), 'List', 1, '089ba78be173e0f8487f2093b2d80d91da1063dbae55eec52d37450496c0deff'), (421, 8, ('Attribute',), 'Constant', 1, '9c79014d1df5b8e1d2c84d797d5031323c90d04063dd347a7ef34ad949c29c89'), (422, 8, ('Attribute',), 'Constant', 1, 'e156463b3b7fcf74c897afcd6330803c58d9cb8d1b3bf2f5db0ff6b04368e500'), (428, 12, ('Name',), 'ListComp', 1, '10e28cecb793cb8098689c389278158ec741ac9c1567ebc6b17e456f14576f23'), (438, 8, ('Name',), 'IfExp', 1, 'db530274134b76302d636ef32137f5efcfffb438c002edb80797712fba30b623'), (439, 8, ('Attribute',), 'IfExp', 1, '53ceeff0a82cf6391fb16cabcbfd1a4d5006ca9026917e185f45e3678fd9fffd'), (440, 8, ('Attribute',), 'List', 1, '089ba78be173e0f8487f2093b2d80d91da1063dbae55eec52d37450496c0deff'), (441, 8, ('Attribute',), 'Constant', 1, '9c79014d1df5b8e1d2c84d797d5031323c90d04063dd347a7ef34ad949c29c89'), (442, 8, ('Attribute',), 'IfExp', 1, '251ccb665e46a2d6913fdb6932782756fabeb1f648460e65da9430f0909d39de'), (446, 8, ('Name',), 'Call', 1, '8278aebb89daca1bdb88cf2f05930a0acf88ee3522564e7c23a6d343e0096b7c'), (447, 8, ('Name',), 'Call', 1, 'c620b4442d758fba689cf7eee99629357173e2a98ac830ec5a83ea78f94dd9fb'), (453, 12, ('Attribute',), 'Call', 1, '8ee171e75b2ec64154cf59b845f4a0a25269b4f59957ceca3381ea19fe4e9e3d'), (454, 12, ('Attribute',), 'Call', 1, '4723c760823d65dfcaf7313a2815192b3efdf48df112d72493109a52927ecc29'), (458, 8, ('Name',), 'Attribute', 1, '0946da4f610efc558516050f8fc4d19648b23c326f4b56464b0bef893a0f8208'), (460, 12, ('Name',), 'Subscript', 1, '6878b3651e4cbb93eadcdb32066ba0ccb67b28bee0904f21d4ffbbbe52f8023d'), (462, 8, ('Name',), 'List', 1, '860460617bf4fbd281ecde256015c07661100b30ad0f446b42202a39678161bc'), (465, 8, ('Attribute',), 'Name', 1, 'c0ef9e280ed0c6059e9cf1ce3311a1c1f7c4156afd094893ebaca013eaed2bd9'), (468, 8, ('Name',), 'IfExp', 1, '2de4f282d58cfef67c021ebb0c762145947792b0c8dfd7e47ffb14093b12dc64'), (469, 8, ('Name',), 'BinOp', 1, '488dda5728467d6cef54268b1acfc6c1022be0453878a287f8ef38e539d703e4'), (470, 8, ('Name',), 'List', 1, '74798418feae4a8db3183fcf50d39f6b351b2d4876133f201f2f8c7af560c8ba'), (472, 12, ('Name',), 'BinOp', 1, 'f8281d7b42aef6618ef388e2220aa5b44df66b958abe902e859d975fd8dbfb73'), (473, 12, ('Name',), 'Call', 1, '1d4767334e06340e71658a9d750383689c6af8cc1168c052d9efb9305f389856'), (474, 12, ('Name',), 'BinOp', 1, 'c5d8f7a253f737a684cd7368c3872b5764eb3bf4b056867d53fb8d8d860262ce'), (476, 16, ('Name',), 'BinOp', 1, 'aad191950c007d58192335fac441ae6db369de6f70ec64d64ef2c55710b7f897'), (485, 16, ('Name',), 'Call', 1, 'e8d143076b2da03d3b9ae2d31681fa691ef48bc4846a4934af62b5b4cb172d2e'), (487, 8, ('Attribute',), 'Name', 1, '0630a40b7b341bc92bc52fe51f9def3571a7864425ae35d9eae126f5a18594a7')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PLAIN_ASSIGNMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 112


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
    return re.findall(r"control plain-assignment", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_plain_assignment_occurrences():
    return len(re.findall(r"plain-assignment", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_plain_assignment_count_exact():
    assert len(plain_assignment_roots()) == \
        EXPECTED_PLAIN_ASSIGNMENT_COUNT


def test_control_plain_assignment_target_roots_exact():
    roots = {k: v for k, v in sorted(Counter(
        t for r in plain_assignment_roots() for t in r[2]).items())}
    assert roots == EXPECTED_TARGET_ROOTS


def test_control_plain_assignment_value_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[3] for r in plain_assignment_roots()).items())}
    assert roots == EXPECTED_VALUE_ROOTS


def test_control_plain_assignment_target_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[4] for r in plain_assignment_roots()).items())}
    assert roots == EXPECTED_TARGET_COUNT_ROOTS


def test_control_plain_assignment_roots_exact():
    assert plain_assignment_roots() == EXPECTED_PLAIN_ASSIGNMENT_ROOTS


def test_control_doc_plain_assignment_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_plain_assignment_occurrences_exact():
    assert doc_plain_assignment_occurrences() == \
        EXPECTED_DOC_PLAIN_ASSIGNMENT_OCCURRENCES


def test_control_plain_assignment_parity_gap_pinned():
    assert len(plain_assignment_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
