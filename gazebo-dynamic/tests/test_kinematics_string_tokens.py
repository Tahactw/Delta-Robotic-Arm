"""Static parity contract (#3344): scripts/kinematics.py string-token
count/roots vs documented string-token anchors.

Pins exact tokenize STRING tokens (f-string FSTRING_* tokens excluded;
prefix = lowercased letters before opening quote, '' = none; quote =
opening quote sequence): total/distinct/singletons, prefix counts
(absent classes pinned zero), quote counts (absent classes pinned
zero), top repeated tokens (count>=2, count desc, token asc, max 10),
positions/roots in source order, and documented ``string-token``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``string-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 2
EXPECTED_DISTINCT = 2
EXPECTED_SINGLETONS = 2
EXPECTED_PREFIXES = {'': 2, 'r': 0, 'b': 0, 'f': 0, 'u': 0, 'rb': 0, 'br': 0, 'rf': 0, 'fr': 0, 'ur': 0, 'ru': 0}
EXPECTED_QUOTES = {'"': 1, "'": 0, '"""': 1, "'''": 0}
EXPECTED_TOP_REPEATED = []
EXPECTED_POSITIONS = [(6, 4), (47, 13)]
EXPECTED_ROOTS = ['"""p platform centre (world). Returns joint angles q (rad, rotation about\n    tangential axis, 0 = upper arm horizontal pointing radially out,\n    positive = elbow moves down) and elbow points.\n    Raises ValueError for a point that is not three finite coordinates,\n    or for a finite point outside the reachable workspace."""', '"__main__"']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 2

PREFIX_CLASSES = ['', 'r', 'b', 'f', 'u', 'rb', 'br', 'rf', 'fr', 'ur', 'ru']
QUOTE_CLASSES = ['"', "'", '"""', "'''"]


def prefix_quote(s):
    i = 0
    while i < len(s) and s[i].isalpha():
        i += 1
    rest = s[i:]
    assert rest[:1] in ('"', chr(39)), s[:50]
    if rest.startswith('"""') or rest.startswith(chr(39) * 3):
        return s[:i].lower(), rest[:3]
    return s[:i].lower(), rest[:1]


def string_tokens():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    return [t for t in toks if t.type == tokenize.STRING]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics string-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"string-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_string_total_exact():
    assert len(string_tokens()) == EXPECTED_TOTAL


def test_kinematics_string_distinct_exact():
    assert len(set(t.string for t in string_tokens())) == EXPECTED_DISTINCT


def test_kinematics_string_singletons_exact():
    counts = Counter(t.string for t in string_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_SINGLETONS


def test_kinematics_string_prefixes_exact():
    counts = Counter(prefix_quote(t.string)[0] for t in string_tokens())
    assert {p: counts.get(p, 0) for p in PREFIX_CLASSES} == EXPECTED_PREFIXES
    assert set(counts) <= set(PREFIX_CLASSES)


def test_kinematics_string_quotes_exact():
    counts = Counter(prefix_quote(t.string)[1] for t in string_tokens())
    assert {q: counts.get(q, 0) for q in QUOTE_CLASSES} == EXPECTED_QUOTES
    assert set(counts) <= set(QUOTE_CLASSES)


def test_kinematics_string_top_repeated_exact():
    counts = Counter(t.string for t in string_tokens())
    top = sorted((kv for kv in counts.items() if kv[1] >= 2),
                 key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top == EXPECTED_TOP_REPEATED


def test_kinematics_string_positions_exact():
    assert [t.start for t in string_tokens()] == EXPECTED_POSITIONS


def test_kinematics_string_roots_exact():
    assert [t.string for t in string_tokens()] == EXPECTED_ROOTS


def test_kinematics_string_fstring_tokens_excluded():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    fstring = [t for t in toks
               if tokenize.tok_name[t.type].startswith("FSTRING")]
    # STRING count is pinned separately; f-string parts never counted there.
    assert all(t.type != tokenize.STRING for t in fstring)


def test_kinematics_doc_string_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(string_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
