"""Static fstring-token parity for gazebo-dynamic/scripts/pid_compare.py vs gazebo-dynamic/PID.md (issue #3439).

Stdlib only; target is tokenized as text, never imported/executed. No sim.
Documented fstring-token anchors: none in gazebo-dynamic/PID.md (code-only divergence pinned).
"""
import collections
import io
import pathlib
import re
import tokenize

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "gazebo-dynamic/scripts/pid_compare.py"
DOC = ROOT / "gazebo-dynamic/PID.md"
EXPECTED_ROWS = [('FSTRING_START', 89, 28, 89, 30, 'f"'), ('FSTRING_MIDDLE', 89, 30, 89, 33, 'tau'), ('FSTRING_END', 89, 36, 89, 37, '"'), ('FSTRING_START', 117, 18, 117, 20, 'f"'), ('FSTRING_MIDDLE', 117, 26, 117, 34, '_payload'), ('FSTRING_END', 117, 43, 117, 44, '"'), ('FSTRING_START', 139, 30, 139, 32, 'f"'), ('FSTRING_MIDDLE', 139, 38, 139, 41, '.4f'), ('FSTRING_END', 139, 42, 139, 43, '"'), ('FSTRING_START', 150, 26, 150, 28, 'f"'), ('FSTRING_MIDDLE', 150, 34, 150, 42, '_payload'), ('FSTRING_END', 150, 51, 150, 52, '"'), ('FSTRING_START', 156, 31, 156, 33, 'f"'), ('FSTRING_MIDDLE', 156, 33, 156, 41, 'payload '), ('FSTRING_MIDDLE', 156, 50, 156, 73, ' kg — joint angle (rad)'), ('FSTRING_END', 156, 73, 156, 74, '"')]
EXPECTED = {'start': 5, 'middle': 6, 'end': 5, 'combined': 16, 'start_dist': {'f"': 5}, 'end_dist': {'"': 5}, 'empty_middle': 0, 'middle_chars': 53, 'max_middle': 23, 'escaped': 0, 'max_depth': 1, 'multiline': 0, 'single_quote_start': 0, 'triple_start': 0, 'prefix_r': 0, 'prefix_b': 0}


def _rows():
    src = SCRIPT.read_text(encoding="utf-8")
    toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    rows = [
        (tokenize.tok_name[t.type], t.start[0], t.start[1], t.end[0], t.end[1], t.string)
        for t in toks
        if t.type in (tokenize.FSTRING_START, tokenize.FSTRING_MIDDLE, tokenize.FSTRING_END)
    ]
    return toks, rows


def test_exact_fstring_token_rows():
    _, rows = _rows()
    assert rows == EXPECTED_ROWS


def test_exact_fstring_token_counts():
    _, rows = _rows()
    kinds = collections.Counter(r[0] for r in rows)
    assert kinds["FSTRING_START"] == EXPECTED["start"]
    assert kinds["FSTRING_MIDDLE"] == EXPECTED["middle"]
    assert kinds["FSTRING_END"] == EXPECTED["end"]
    assert len(rows) == EXPECTED["combined"]


def test_fstring_token_distributions_and_middle_stats():
    _, rows = _rows()
    starts = [r for r in rows if r[0] == "FSTRING_START"]
    middles = [r for r in rows if r[0] == "FSTRING_MIDDLE"]
    ends = [r for r in rows if r[0] == "FSTRING_END"]
    assert dict(collections.Counter(r[5] for r in starts)) == EXPECTED["start_dist"]
    assert dict(collections.Counter(r[5] for r in ends)) == EXPECTED["end_dist"]
    assert sum(r[5] == "" for r in middles) == EXPECTED["empty_middle"] == 0
    assert sum(len(r[5]) for r in middles) == EXPECTED["middle_chars"]
    assert max((len(r[5]) for r in middles), default=0) == EXPECTED["max_middle"]
    assert sum("{{" in r[5] or "}}" in r[5] for r in middles) == EXPECTED["escaped"] == 0


def test_fstring_nesting_multiline_and_absent_classes():
    toks, rows = _rows()
    depth = max_depth = multiline = 0
    stack = []
    for t in toks:
        if t.type == tokenize.FSTRING_START:
            depth += 1
            max_depth = max(max_depth, depth)
            stack.append(t)
        elif t.type == tokenize.FSTRING_END:
            depth -= 1
            if stack.pop().start[0] != t.end[0]:
                multiline += 1
    assert depth == 0
    assert max_depth == EXPECTED["max_depth"] == 1
    assert multiline == EXPECTED["multiline"] == 0
    starts = [r[5] for r in rows if r[0] == "FSTRING_START"]
    assert sum("'" in x for x in starts) == EXPECTED["single_quote_start"] == 0
    assert sum(chr(34) * 3 in x or chr(39) * 3 in x for x in starts) == EXPECTED["triple_start"] == 0
    assert sum(x.lower().startswith(("rf", "fr")) for x in starts) == EXPECTED["prefix_r"] == 0
    assert sum(x.lower().startswith(("bf", "fb")) for x in starts) == EXPECTED["prefix_b"] == 0


def test_documented_fstring_token_anchors_parity():
    doc = DOC.read_text(encoding="utf-8")
    # No documented fstring-token anchors: code-only divergence, pinned.
    assert len(re.findall(r"fstring", doc, re.I)) == 0
    assert len(re.findall(r"f-string", doc, re.I)) == 0
    assert doc.count("FSTRING") == 0
    assert "kp=8, kd=0.55, ki=1.2" in doc
    assert "hard cap 1.40" in doc
    assert "integral clamp ±0.03" in doc
    assert "PD seed 42 | interrupted by VM restart, not claimed" in doc
