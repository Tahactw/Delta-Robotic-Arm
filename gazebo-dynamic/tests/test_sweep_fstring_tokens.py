"""Static fstring-token parity for gazebo-dynamic/scripts/sweep.py vs gazebo-dynamic/THROUGHPUT.md (issue #3441).

Stdlib only; target is tokenized as text, never imported/executed. No sim.
Documented fstring-token anchors: none in gazebo-dynamic/THROUGHPUT.md (code-only divergence pinned).
"""
import collections
import io
import pathlib
import re
import tokenize

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "gazebo-dynamic/scripts/sweep.py"
DOC = ROOT / "gazebo-dynamic/THROUGHPUT.md"
EXPECTED_ROWS = [('FSTRING_START', 69, 10, 69, 12, 'f"'), ('FSTRING_MIDDLE', 69, 12, 69, 18, 'wrote '), ('FSTRING_MIDDLE', 69, 24, 69, 26, ' ('), ('FSTRING_MIDDLE', 69, 37, 69, 43, ' rows)'), ('FSTRING_END', 69, 43, 69, 44, '"'), ('FSTRING_START', 77, 10, 77, 12, 'f"'), ('FSTRING_MIDDLE', 77, 12, 77, 31, 'analytic feasible: '), ('FSTRING_MIDDLE', 77, 46, 77, 47, '/'), ('FSTRING_MIDDLE', 77, 58, 77, 67, ' points; '), ('FSTRING_END', 77, 67, 77, 68, '"'), ('FSTRING_START', 102, 12, 102, 14, 'f"'), ('FSTRING_MIDDLE', 102, 14, 102, 23, 'stacking_'), ('FSTRING_MIDDLE', 102, 34, 102, 50, '_per_color_over_'), ('FSTRING_END', 102, 50, 102, 51, '"'), ('FSTRING_START', 103, 12, 103, 14, 'f"'), ('FSTRING_MIDDLE', 103, 44, 103, 55, '_layer1_max'), ('FSTRING_END', 103, 55, 103, 56, '"'), ('FSTRING_START', 110, 23, 110, 25, 'f"'), ('FSTRING_MIDDLE', 110, 25, 110, 43, 'scenario_invalid: '), ('FSTRING_END', 110, 48, 110, 49, '"'), ('FSTRING_START', 173, 26, 173, 28, 'f"'), ('FSTRING_MIDDLE', 173, 48, 173, 50, ': '), ('FSTRING_END', 173, 55, 173, 56, '"')]
EXPECTED = {'start': 6, 'middle': 11, 'end': 6, 'combined': 23, 'start_dist': {'f"': 6}, 'end_dist': {'"': 6}, 'empty_middle': 0, 'middle_chars': 99, 'max_middle': 19, 'escaped': 0, 'max_depth': 1, 'multiline': 0, 'single_quote_start': 0, 'triple_start': 0, 'prefix_r': 0, 'prefix_b': 0}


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
    assert "MEASURED-VERIFIED 12/12" in doc
    assert "cycle 10.36 s/cube" in doc
    assert "saturation 0.79%" in doc
    assert "13.0 cubes/min claim are withdrawn" in doc
