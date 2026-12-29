"""3226 pid_compare.py keyword-token count/roots vs PID.md (static).
Text only; target never imported/executed. Keyword tokens are tokenize
NAME tokens where keyword.iskeyword, excluding None/True/False constants;
documented set is exact pid-compare keyword-token anchors.
"""
import collections,io,keyword,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
ROWS=[(t.start[0],t.start[1],t.string) for t in TOKS if t.type==tokenize.NAME and keyword.iskeyword(t.string) and t.string not in ("None","True","False")]
EXPECTED_ROWS=[(23, 0, 'import'), (25, 0, 'from'), (25, 13, 'import'), (33, 0, 'def'), (40, 4, 'return'), (43, 0, 'def'), (50, 4, 'for'), (50, 10, 'in'), (63, 22, 'for'), (63, 38, 'in'), (63, 46, 'if'), (65, 12, 'for'), (65, 28, 'in'), (65, 36, 'if'), (66, 4, 'return'), (68, 42, 'for'), (68, 58, 'in'), (73, 22, 'for'), (73, 37, 'in'), (74, 39, 'for'), (74, 56, 'in'), (76, 26, 'for'), (76, 43, 'in'), (81, 0, 'def'), (82, 4, 'with'), (82, 20, 'as'), (84, 4, 'def'), (85, 15, 'for'), (85, 21, 'in'), (85, 29, 'if'), (86, 8, 'if'), (86, 11, 'not'), (87, 12, 'return'), (88, 43, 'for'), (88, 49, 'in'), (89, 41, 'for'), (89, 47, 'in'), (89, 52, 'for'), (89, 58, 'in'), (90, 8, 'return'), (95, 49, 'for'), (95, 55, 'in'), (97, 43, 'for'), (97, 49, 'in'), (98, 58, 'for'), (98, 64, 'in'), (99, 57, 'for'), (99, 63, 'in'), (101, 4, 'return'), (101, 25, 'lambda'), (102, 32, 'lambda'), (103, 29, 'lambda'), (106, 0, 'def'), (115, 4, 'for'), (115, 17, 'in'), (116, 8, 'for'), (116, 20, 'in'), (120, 13, 'for'), (120, 20, 'in'), (122, 4, 'for'), (122, 13, 'in'), (130, 4, 'with'), (130, 67, 'as'), (132, 4, 'with'), (133, 26, 'as'), (138, 8, 'for'), (138, 17, 'in'), (139, 44, 'for'), (139, 50, 'in'), (144, 4, 'import'), (146, 4, 'import'), (146, 29, 'as'), (148, 4, 'for'), (148, 21, 'in'), (149, 8, 'for'), (149, 17, 'in'), (151, 36, 'for'), (151, 42, 'in'), (151, 58, 'for'), (151, 64, 'in'), (153, 36, 'for'), (153, 42, 'in'), (153, 58, 'for'), (153, 64, 'in'), (159, 8, 'for'), (159, 15, 'in'), (168, 0, 'if')]
EXPECTED_DIST={'as': 4, 'def': 5, 'for': 28, 'from': 1, 'if': 5, 'import': 4, 'in': 28, 'lambda': 3, 'not': 1, 'return': 5, 'with': 3}
SOFT=[t.string for t in TOKS if t.type==tokenize.NAME and keyword.issoftkeyword(t.string)]
def test_exact_keyword_total_and_distinct():
    assert len(ROWS)==87
    assert len({r[2] for r in ROWS})==11
def test_exact_keyword_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_keyword_distribution(): assert dict(sorted(collections.Counter(r[2] for r in ROWS).items()))==EXPECTED_DIST
def test_exact_keyword_roots():
    assert len(SOFT)==15
    assert dict(sorted(collections.Counter(SOFT).items()))=={'_': 15}
    assert sum(1 for r in ROWS if r[2] in ("None","True","False"))==0
def test_doc_keyword_token_anchors_and_values():
    assert re.findall(r'(?i)keyword-token\w*|keyword token\w*',DOC)==[]
    assert 'pid-compare keyword-token' not in DOC.lower()
    assert re.findall(r'(?i)keyword\w*',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
