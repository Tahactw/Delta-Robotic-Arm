"""Static fstring-token parity for gazebo-dynamic/scripts/seed_gate.py vs gazebo-dynamic/RUNBOOK.md (issue #3440).

Stdlib only; target is tokenized as text, never imported/executed. No sim.
Documented fstring-token anchors: none in gazebo-dynamic/RUNBOOK.md (code-only divergence pinned).
"""
import collections
import io
import pathlib
import re
import tokenize

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "gazebo-dynamic/scripts/seed_gate.py"
DOC = ROOT / "gazebo-dynamic/RUNBOOK.md"
EXPECTED_ROWS = [('FSTRING_START', 105, 24, 105, 26, 'f"'), ('FSTRING_MIDDLE', 105, 32, 105, 35, ": '"), ('FSTRING_MIDDLE', 105, 40, 105, 66, "' must be an integer, got "), ('FSTRING_END', 105, 75, 105, 76, '"'), ('FSTRING_START', 111, 25, 111, 27, 'f"'), ('FSTRING_MIDDLE', 111, 27, 111, 42, 'run_result_seed'), ('FSTRING_MIDDLE', 111, 48, 111, 53, '.json'), ('FSTRING_END', 111, 53, 111, 54, '"'), ('FSTRING_START', 113, 24, 113, 26, 'f"'), ('FSTRING_MIDDLE', 113, 26, 113, 54, 'missing run result for seed '), ('FSTRING_MIDDLE', 113, 60, 113, 62, ': '), ('FSTRING_END', 113, 68, 113, 69, '"'), ('FSTRING_START', 117, 24, 117, 26, 'f"'), ('FSTRING_MIDDLE', 117, 32, 117, 61, ': unreadable/malformed JSON ('), ('FSTRING_MIDDLE', 117, 66, 117, 67, ')'), ('FSTRING_END', 117, 67, 117, 68, '"'), ('FSTRING_START', 119, 24, 119, 26, 'f"'), ('FSTRING_MIDDLE', 119, 32, 119, 65, ': top level must be a JSON object'), ('FSTRING_END', 119, 65, 119, 66, '"'), ('FSTRING_START', 122, 24, 122, 26, 'f"'), ('FSTRING_MIDDLE', 122, 32, 122, 45, ': seed field '), ('FSTRING_MIDDLE', 122, 58, 122, 88, ' does not match filename seed '), ('FSTRING_END', 122, 94, 122, 95, '"'), ('FSTRING_START', 127, 24, 127, 26, 'f"'), ('FSTRING_MIDDLE', 127, 32, 127, 57, ': cubes must be > 0, got '), ('FSTRING_END', 127, 64, 127, 65, '"'), ('FSTRING_START', 130, 28, 130, 30, 'f"'), ('FSTRING_MIDDLE', 130, 36, 130, 38, ': '), ('FSTRING_MIDDLE', 130, 44, 130, 45, '='), ('FSTRING_MIDDLE', 130, 52, 130, 70, ' outside 0..cubes='), ('FSTRING_END', 130, 77, 130, 78, '"'), ('FSTRING_START', 138, 24, 138, 26, 'f"'), ('FSTRING_MIDDLE', 138, 32, 138, 38, ': row '), ('FSTRING_MIDDLE', 138, 50, 138, 58, ' column '), ('FSTRING_MIDDLE', 138, 66, 138, 80, ' not numeric: '), ('FSTRING_END', 138, 87, 138, 88, '"'), ('FSTRING_START', 140, 24, 140, 26, 'f"'), ('FSTRING_MIDDLE', 140, 32, 140, 38, ': row '), ('FSTRING_MIDDLE', 140, 50, 140, 58, ' column '), ('FSTRING_MIDDLE', 140, 66, 140, 79, ' not finite: '), ('FSTRING_END', 140, 86, 140, 87, '"'), ('FSTRING_START', 146, 25, 146, 27, 'f"'), ('FSTRING_MIDDLE', 146, 27, 146, 43, 'control_log_seed'), ('FSTRING_MIDDLE', 146, 49, 146, 53, '.csv'), ('FSTRING_END', 146, 53, 146, 54, '"'), ('FSTRING_START', 148, 24, 148, 26, 'f"'), ('FSTRING_MIDDLE', 148, 26, 148, 55, 'missing control log for seed '), ('FSTRING_MIDDLE', 148, 61, 148, 63, ': '), ('FSTRING_END', 148, 69, 148, 70, '"'), ('FSTRING_START', 156, 32, 156, 34, 'f"'), ('FSTRING_MIDDLE', 156, 40, 156, 76, ': missing closure_mm column (found: '), ('FSTRING_MIDDLE', 156, 99, 156, 100, ')'), ('FSTRING_END', 156, 100, 156, 101, '"'), ('FSTRING_START', 159, 32, 159, 34, 'f"'), ('FSTRING_MIDDLE', 159, 40, 159, 78, ': no tau<N>/torque<N> columns (found: '), ('FSTRING_MIDDLE', 159, 101, 159, 102, ')'), ('FSTRING_END', 159, 102, 159, 103, '"'), ('FSTRING_START', 169, 24, 169, 26, 'f"'), ('FSTRING_MIDDLE', 169, 32, 169, 50, ': unreadable CSV ('), ('FSTRING_MIDDLE', 169, 55, 169, 56, ')'), ('FSTRING_END', 169, 56, 169, 57, '"'), ('FSTRING_START', 171, 24, 171, 26, 'f"'), ('FSTRING_MIDDLE', 171, 32, 171, 46, ': no data rows'), ('FSTRING_END', 171, 46, 171, 47, '"'), ('FSTRING_START', 203, 16, 203, 18, 'f"'), ('FSTRING_MIDDLE', 203, 18, 203, 23, 'seed '), ('FSTRING_MIDDLE', 203, 29, 203, 30, ' '), ('FSTRING_MIDDLE', 203, 36, 203, 37, ' '), ('FSTRING_MIDDLE', 203, 44, 203, 47, '.4g'), ('FSTRING_MIDDLE', 203, 54, 203, 64, ' violates '), ('FSTRING_MIDDLE', 203, 74, 203, 75, ' '), ('FSTRING_MIDDLE', 203, 82, 203, 83, 'g'), ('FSTRING_END', 203, 90, 203, 91, '"'), ('FSTRING_START', 210, 24, 210, 26, 'f"'), ('FSTRING_MIDDLE', 210, 26, 210, 55, 'results directory not found: '), ('FSTRING_END', 210, 68, 210, 69, '"'), ('FSTRING_START', 219, 8, 219, 10, 'f"'), ('FSTRING_MIDDLE', 219, 10, 219, 19, '(pick >= '), ('FSTRING_MIDDLE', 219, 52, 219, 53, 'g'), ('FSTRING_MIDDLE', 219, 54, 219, 57, '%, '), ('FSTRING_END', 219, 57, 219, 58, '"'), ('FSTRING_START', 220, 8, 220, 10, 'f"'), ('FSTRING_MIDDLE', 220, 10, 220, 26, 'closure mean <= '), ('FSTRING_MIDDLE', 220, 58, 220, 59, 'g'), ('FSTRING_MIDDLE', 220, 60, 220, 65, ' mm, '), ('FSTRING_END', 220, 65, 220, 66, '"'), ('FSTRING_START', 221, 8, 221, 10, 'f"'), ('FSTRING_MIDDLE', 221, 10, 221, 25, 'closure max <= '), ('FSTRING_MIDDLE', 221, 56, 221, 57, 'g'), ('FSTRING_MIDDLE', 221, 58, 221, 63, ' mm, '), ('FSTRING_END', 221, 63, 221, 64, '"'), ('FSTRING_START', 222, 8, 222, 10, 'f"'), ('FSTRING_MIDDLE', 222, 10, 222, 24, 'saturation <= '), ('FSTRING_MIDDLE', 222, 55, 222, 56, 'g'), ('FSTRING_MIDDLE', 222, 57, 222, 62, '% at '), ('FSTRING_MIDDLE', 222, 78, 222, 79, 'g'), ('FSTRING_MIDDLE', 222, 80, 222, 89, ' N*m cap)'), ('FSTRING_END', 222, 89, 222, 90, '"'), ('FSTRING_START', 225, 8, 225, 10, 'f"'), ('FSTRING_MIDDLE', 225, 18, 225, 20, '>4'), ('FSTRING_MIDDLE', 225, 21, 225, 22, ' '), ('FSTRING_MIDDLE', 225, 30, 225, 33, '>12'), ('FSTRING_MIDDLE', 225, 34, 225, 35, ' '), ('FSTRING_MIDDLE', 225, 51, 225, 54, '>13'), ('FSTRING_MIDDLE', 225, 55, 225, 56, ' '), ('FSTRING_MIDDLE', 225, 71, 225, 74, '>12'), ('FSTRING_MIDDLE', 225, 75, 225, 76, ' '), ('FSTRING_END', 225, 76, 225, 77, '"'), ('FSTRING_START', 226, 8, 226, 10, 'f"'), ('FSTRING_MIDDLE', 226, 24, 226, 27, '>18'), ('FSTRING_MIDDLE', 226, 28, 226, 36, '  result'), ('FSTRING_END', 226, 36, 226, 37, '"'), ('FSTRING_START', 231, 12, 231, 14, 'f"'), ('FSTRING_MIDDLE', 231, 22, 231, 24, '>4'), ('FSTRING_MIDDLE', 231, 25, 231, 26, ' '), ('FSTRING_END', 231, 26, 231, 27, '"'), ('FSTRING_START', 232, 12, 232, 14, 'f"'), ('FSTRING_MIDDLE', 232, 26, 232, 27, '/'), ('FSTRING_MIDDLE', 232, 36, 232, 37, ' '), ('FSTRING_MIDDLE', 232, 57, 232, 61, '5.1f'), ('FSTRING_MIDDLE', 232, 62, 232, 64, '% '), ('FSTRING_END', 232, 64, 232, 65, '"'), ('FSTRING_START', 233, 12, 233, 14, 'f"'), ('FSTRING_MIDDLE', 233, 33, 233, 39, '>10.4f'), ('FSTRING_MIDDLE', 233, 40, 233, 44, ' mm '), ('FSTRING_END', 233, 44, 233, 45, '"'), ('FSTRING_START', 234, 12, 234, 14, 'f"'), ('FSTRING_MIDDLE', 234, 32, 234, 37, '>9.3f'), ('FSTRING_MIDDLE', 234, 38, 234, 42, ' mm '), ('FSTRING_END', 234, 42, 234, 43, '"'), ('FSTRING_START', 235, 12, 235, 14, 'f"'), ('FSTRING_MIDDLE', 235, 32, 235, 33, '/'), ('FSTRING_MIDDLE', 235, 45, 235, 46, ' '), ('FSTRING_MIDDLE', 235, 64, 235, 68, '5.3f'), ('FSTRING_MIDDLE', 235, 69, 235, 72, '%  '), ('FSTRING_END', 235, 72, 235, 73, '"'), ('FSTRING_START', 236, 12, 236, 14, 'f"'), ('FSTRING_END', 236, 46, 236, 47, '"'), ('FSTRING_START', 239, 25, 239, 27, 'f"'), ('FSTRING_MIDDLE', 239, 27, 239, 38, '     FAIL: '), ('FSTRING_END', 239, 47, 239, 48, '"'), ('FSTRING_START', 241, 17, 241, 19, 'f"'), ('FSTRING_MIDDLE', 241, 19, 241, 25, 'Gate: '), ('FSTRING_MIDDLE', 241, 56, 241, 58, ' ('), ('FSTRING_MIDDLE', 241, 72, 241, 81, ' seed(s))'), ('FSTRING_END', 241, 81, 241, 82, '"'), ('FSTRING_START', 262, 21, 262, 23, 'f"'), ('FSTRING_MIDDLE', 262, 23, 262, 38, 'run_result_seed'), ('FSTRING_MIDDLE', 262, 44, 262, 49, '.json'), ('FSTRING_END', 262, 49, 262, 50, '"'), ('FSTRING_START', 266, 25, 266, 27, 'f"'), ('FSTRING_MIDDLE', 266, 38, 266, 41, '.3f'), ('FSTRING_MIDDLE', 266, 42, 266, 47, ',0.0,'), ('FSTRING_MIDDLE', 266, 52, 266, 53, ','), ('FSTRING_END', 266, 57, 266, 58, '"'), ('FSTRING_START', 267, 21, 267, 23, 'f"'), ('FSTRING_MIDDLE', 267, 23, 267, 39, 'control_log_seed'), ('FSTRING_MIDDLE', 267, 45, 267, 49, '.csv'), ('FSTRING_END', 267, 49, 267, 50, '"'), ('FSTRING_START', 277, 14, 277, 16, 'f"'), ('FSTRING_MIDDLE', 277, 47, 277, 49, ': '), ('FSTRING_END', 277, 55, 277, 56, '"'), ('FSTRING_START', 277, 60, 277, 62, 'f"'), ('FSTRING_MIDDLE', 277, 62, 277, 64, ' ('), ('FSTRING_MIDDLE', 277, 72, 277, 73, ')'), ('FSTRING_END', 277, 73, 277, 74, '"'), ('FSTRING_START', 329, 10, 329, 12, 'f"'), ('FSTRING_MIDDLE', 329, 12, 329, 23, 'self-test: '), ('FSTRING_END', 329, 93, 329, 94, '"'), ('FSTRING_START', 342, 28, 342, 30, 'f"'), ('FSTRING_MIDDLE', 342, 30, 342, 43, 'invalid seed '), ('FSTRING_MIDDLE', 342, 51, 342, 63, ' in --seeds '), ('FSTRING_END', 342, 70, 342, 71, '"'), ('FSTRING_START', 391, 18, 391, 20, 'f"'), ('FSTRING_MIDDLE', 391, 20, 391, 37, 'error: threshold '), ('FSTRING_MIDDLE', 391, 43, 391, 73, ' must be finite and >= 0, got '), ('FSTRING_END', 391, 80, 391, 81, '"'), ('FSTRING_START', 408, 14, 408, 16, 'f"'), ('FSTRING_MIDDLE', 408, 16, 408, 23, 'error: '), ('FSTRING_END', 408, 28, 408, 29, '"')]
EXPECTED = {'start': 41, 'middle': 98, 'end': 41, 'combined': 180, 'start_dist': {'f"': 41}, 'end_dist': {'"': 41}, 'empty_middle': 0, 'middle_chars': 820, 'max_middle': 38, 'escaped': 0, 'max_depth': 1, 'multiline': 0, 'single_quote_start': 0, 'triple_start': 0, 'prefix_r': 0, 'prefix_b': 0}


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
    assert "1.40" in doc
    assert "6/6 verified" in doc
