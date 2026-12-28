"""Static parity contract (#3010): scripts/control.py string-literal
count/value roots vs CONTROL.md control string-literal anchors.

Pins the exact string-literal count (AST Constant str), unique-value
count, empty/single-char counts, max length and per-literal roots
(position, length, sha256 of the value) in control.py, and the
documented ``control string-literal`` anchor occurrences in CONTROL.md
(exact set as it stands), so the code/doc state is pinned exactly.
Stdlib only; parsed as AST/text, the target script is never imported
or executed.
"""
import ast
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_STRING_LITERAL_COUNT = 62
EXPECTED_UNIQUE_VALUE_COUNT = 53
EXPECTED_EMPTY_COUNT = 0
EXPECTED_SINGLE_CHAR_COUNT = 1
EXPECTED_MAX_LENGTH = 2288
EXPECTED_STRING_LITERAL_ROOTS = [(1, 0, 2288, '9451ab6d14a42d7182145d20b80d684c727c050d94c675f0e92e25e84f4f03a6'), (45, 4, 408, 'a14b64151d6f6171cc00fa014a8d6c4fbff05f7fbb658d1f8f224d934675f779'), (54, 33, 21, '1476a144e4010db248da9a4d550c59f04e6d2d24542a5c6699366ece45eca3ea'), (62, 4, 426, 'be85d77b68fc4c601c491181261b45540211f5ac06cee092850ee4f293f84188'), (73, 29, 31, 'dea30d7515e52c90091796b3845f9432d627048b7b3350869fc9250128e18c26'), (94, 8, 63, '006cf1b286737fb39bc8b8422dbd753887720b4a49d0c897617a65d88acaf810'), (140, 4, 395, 'b18e0760947c56eef9b4def5ad597961883e6e2a039a271c86f9888c69eb0d67'), (149, 25, 21, '3af582c85694c14fdde9f719abecc7dd8604a5ad84977c50133b13f7eaff04a6'), (154, 4, 196, '96e7fdce7caaed78e715c879fbeb8d4cd88c0c26d6668b660ddc4e2e26f61f46'), (183, 4, 296, '0794d9e9fbc31b930f841271de93b325a059c7b6ece4f134e594b740954dcf4a'), (199, 4, 477, 'ae3967dc3fa9aa1bdacf7bd061941208c627cfe2a3ed810052612d4de6d78103'), (215, 32, 5, '973e223542ffe23e2d24b97d1a473552e3c80fa47f5f46783cb6cb77f195216e'), (216, 37, 10, '252c3204635e83b8ac9e191e186eeb1f64285f4927f17c8768972953408b74cb'), (227, 4, 341, '0b646af616052262ec6cbed017dcca82809c793bdb2ac5e162964e0093413b9f'), (236, 34, 2, '5147a6de6c26ca2472e0b20e803a1ba7fe6643775294aa714b6263bf176c37d1'), (237, 34, 2, 'f66025c51e65b02ffdaf55ea9460656a0b79598cb7db1514dc7a23a81b4cf1aa'), (238, 34, 2, '2b84b2a9020f8b086b7709581ca4586a459938f80e0393abce3840dba921694a'), (239, 35, 3, '45e84635bc4803c5cc5d456c798a13d37a7fd184f76b012b01c01676d5ce46c0'), (241, 29, 20, 'dbac21a0b5e53f62a2d22b5c372dcd77c45bd013a5bffb95a0ae640ec9138191'), (247, 32, 5, 'ca00fccfb408989eddc401062c4d1219a6aceb6b9b55412357f1790862e8f178'), (248, 36, 9, 'a9047080ae560dd337c364a5a41703f611a6b6c294f9ad0a6c7d70a9f93e07bb'), (249, 38, 11, 'd8a157e172ad5e207ff2c9e2a42c37ead58523e9c763f6c22252a20125d38952'), (250, 29, 2, 'fefbdb67a3b2d570a0c29fd64907931f9340cc93cdf53b2f724c0674ac8a6024'), (252, 29, 19, 'a2d3edf4198dfff3694418728643f8728c2301718c9d94bb772d70f9ff7fc161'), (275, 4, 340, '5b899e69d8403c6205e1c8ecde05f511c5a70ab69bb1bcd4fa82b314f204f840'), (284, 40, 8, '4e0beafe93e422b77e98d8a288b225571ba1b285c11d587be2ab5de6b259387b'), (286, 29, 21, '1f25bfa1816228338f5e4df44b434e33cde3304ec8e5bc02723944862388201f'), (290, 33, 6, '34a04005bcaf206eec990bd9637d9fdb6725e0a0c0d4aebf003f17f4c956eb5c'), (291, 34, 7, '97b0560280ed60a5a1eaa1bc45492543c8a986ad5a25b468c427eb83c3e88191'), (304, 4, 576, '7bf6fb1cf664535041f92e2d2c8344b226bcc7ab0b0c621ba176ba20d9cec41c'), (319, 29, 40, '5b5a7dec49076215dbf8d796b20ba47f450ca98ddfdb305933b55926a23e1edd'), (343, 29, 18, '9cb875810e85913a5386da465a798dcabdabe495bc3798ae4914316dda0e56d8'), (354, 4, 64, '482d5ce148e45ca558f32031a6264324ce6fcabce303cf13565a2574579674dd'), (366, 16, 7, '24baa7a731ce04b431af93d94cba8e0160a0e6a4607edc2d70c595dd098e56cf'), (366, 30, 9, 'e4e60d4ebf35576ca4883282bb988dc9e71f20306f2c882480637619bde55025'), (366, 46, 14, '989fe1a1671ff23b459e26e58dbc2904a0d22e71d6cdfd1e676379924e3d833c'), (367, 16, 17, 'b8eb67633b2fb0624b1230c9bcb17c4e6899f6c8a6fc1b6c3bc0f2b262c1cc79'), (367, 43, 18, 'b3247b90d2ad5a3e0603cdea2f6f2ed07da055e7eb7abb9dc97b017d15b8b809'), (368, 18, 7, '24baa7a731ce04b431af93d94cba8e0160a0e6a4607edc2d70c595dd098e56cf'), (370, 22, 9, 'e4e60d4ebf35576ca4883282bb988dc9e71f20306f2c882480637619bde55025'), (371, 18, 14, '989fe1a1671ff23b459e26e58dbc2904a0d22e71d6cdfd1e676379924e3d833c'), (371, 48, 14, '989fe1a1671ff23b459e26e58dbc2904a0d22e71d6cdfd1e676379924e3d833c'), (373, 32, 17, 'b8eb67633b2fb0624b1230c9bcb17c4e6899f6c8a6fc1b6c3bc0f2b262c1cc79'), (374, 32, 18, 'b3247b90d2ad5a3e0603cdea2f6f2ed07da055e7eb7abb9dc97b017d15b8b809'), (379, 18, 19, '948d62388f5ce6351b1553f533028f0fd8b392d7158ee04daf8574e075525ee3'), (380, 22, 9, 'e4e60d4ebf35576ca4883282bb988dc9e71f20306f2c882480637619bde55025'), (380, 43, 7, '24baa7a731ce04b431af93d94cba8e0160a0e6a4607edc2d70c595dd098e56cf'), (388, 4, 862, '21c94c94db91dbd28e8363f73df7db52fb430f24101c70b5f6782010ef02fc5b'), (408, 37, 5, '022182321ca77c391efe7518cee427e696830ddd49215af5abbe22c228af79b6'), (409, 42, 16, 'dc9a7c94507a398773420217aa8e9c78de2ff80369300b68be07370980d6d46f'), (411, 40, 12, '91fd54e768a1e80e288d24dd1cfc47403eabf5a87565cd2680143ffab60512f7'), (412, 44, 16, '8dbacbdb003e6c722aa71cf55b7fa8b7abc5d2b96ff65940de963be2bb1f6e80'), (414, 39, 7, 'abace7bc075743c0bb2d80b6afa876f8bceac831110eaccc73eef70440f80aa1'), (417, 29, 62, '02e4efa474ef389352603e37d6a9eb907ed077dd778c32ba63adc6b67fe10917'), (425, 28, 5, '159cde46eb58bbabb031113ec2c5a1b6f54f3f964e0bc2089669788a7294841f'), (426, 8, 54, 'd556f30af2ff237e6de8234ee6d3d612d450a349ab43a8d3f8f65998df0547bb'), (431, 24, 30, '2f087e8610b54eddef4c2737c83bd9f6e8c9b9098b85b5c819a04588a0e4de47'), (434, 24, 31, 'a29efb8062aa3d70bb7d50d67b9bfc10642f364703229fdd6e0b7673aa62feeb'), (438, 35, 1, '8e35c2cd3bf6641bdb0e2050b76932cbb2e6034a0ddacc1d9bea82a6ba57f7cf'), (445, 8, 61, '26f3fec7bc7bc3256902c9d3b13d9c4c92018babb56d4a0330fd3f8b788c3f61'), (447, 29, 2, 'fefbdb67a3b2d570a0c29fd64907931f9340cc93cdf53b2f724c0674ac8a6024'), (449, 29, 23, '295e731c001b5511a974e034acc53d33b3523efe596ad1992821423c16107d2f')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_STRING_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 62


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
    return re.findall(r"control string-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_string_literal_occurrences():
    return len(re.findall(r"string-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_string_literal_count_exact():
    assert len(string_literal_roots()) ==         EXPECTED_STRING_LITERAL_COUNT


def test_control_string_literal_unique_value_count_exact():
    assert len({r[3] for r in string_literal_roots()}) ==         EXPECTED_UNIQUE_VALUE_COUNT


def test_control_string_literal_empty_count_exact():
    assert sum(1 for r in string_literal_roots()
               if r[2] == 0) == EXPECTED_EMPTY_COUNT


def test_control_string_literal_single_char_count_exact():
    assert sum(1 for r in string_literal_roots()
               if r[2] == 1) == EXPECTED_SINGLE_CHAR_COUNT


def test_control_string_literal_max_length_exact():
    assert max((r[2] for r in string_literal_roots()),
               default=0) == EXPECTED_MAX_LENGTH


def test_control_string_literal_roots_exact():
    assert string_literal_roots() == EXPECTED_STRING_LITERAL_ROOTS


def test_control_doc_string_literal_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_string_literal_occurrences_exact():
    assert doc_string_literal_occurrences() ==         EXPECTED_DOC_STRING_LITERAL_OCCURRENCES


def test_control_string_literal_parity_gap_pinned():
    assert len(string_literal_roots()) - len(doc_anchors()) ==         EXPECTED_PARITY_GAP
